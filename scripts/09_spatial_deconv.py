"""Step 9f: reference-based cell-type deconvolution of Visium spots (GSE206391 all sections; GSE197023 AD).

Method (RCTD-like, implemented with NNLS; spacexr could not be installed on the analysis machine):
  Reference  Reynolds 2021 skin atlas (raw counts, h5py streaming). Fine labels are merged into 16 types;
             up to 1000 cells per type are sampled (seed 0). Profile = mean per-cell fraction of counts.
  Markers    per type, genes with CP10k >= 0.5 in that type and log2FC >= 1.5 vs the mean of the other types;
             top 60 per type by log2FC, restricted to genes present in the Visium data.
  Platform   per dataset, bulk proportions are fitted by NNLS; per-gene scaling = observed bulk / fitted bulk
             (clipped to [0.1, 10]), applied to the reference (as in RCTD's platform-effect normalisation).
  Spots      NNLS of each spot's marker-gene count fractions against the scaled reference, rows weighted by
             1 / sqrt(bulk expression) (approximate Poisson variance); weights renormalised to sum to 1.
             Proportions are of RNA, not of cell numbers. Immune proportions are small and depend on the gene
             weighting (tested: none, 1/sqrt(bulk), 1/bulk; same direction for the epidermal / dermal shifts, but
             absolute immune fractions differ several-fold), so they are used for ranking within a gene, not as counts.
Outputs:
  work/spatial/deconv_spots.parquet               per-spot proportions (+ x, y for GSE206391)
  results/deconv_section_composition.tsv          mean proportion per section
  results/deconv_celltype_L_vs_NL.tsv             composition L vs NL (paired over patients)
  results/deconv_gene_celltype.tsv                gene x cell-type depth-partial Spearman r over spots, top type,
                                                  and L vs NL of the gene within spots dominated by its top type
  results/figures/deconv_*.png
"""
import importlib.util, re
import h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.optimize import nnls
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
from matplotlib.collections import PatchCollection


def load(name):
    s = importlib.util.spec_from_file_location(name, __file__.replace("09_spatial_deconv.py", f"{name}.py"))
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


c = load("09_spatial_common"); vis = load("09_spatial_visium"); rep = load("09_spatial_visium_repl")
REY = c.SP.parent / "scrna" / "submission_210120.h5ad"
OUTW = c.ROOT / "work" / "spatial"; FIG = c.RES / "figures"; FIG.mkdir(exist_ok=True)
KEY_GENES = ["IL18R1", "IL1RL1", "IL2RA", "CCR7", "OVOL1", "IL23R", "TNFAIP3", "FLG", "GATA3", "IL18RAP", "PPIF", "TUBG1"]
TYPES = [(r"^(Undifferentiated|Proliferating)_KC", "KC_basal"), (r"^Differentiated_KC", "KC_differentiated"),
         (r"^F\d", "Fibroblast"), (r"^VE\d", "Vascular_endothelium"), (r"^LE\d", "Lymphatic_endothelium"),
         (r"^Pericyte", "Pericyte"), (r"^Melanocyte", "Melanocyte"), (r"^Schwann", "Schwann"),
         (r"^Treg", "Treg"), (r"^Th$", "T_helper"), (r"^Tc", "T_cytotoxic"), (r"^(ILC|NK)", "NK_ILC"),
         (r"^(Inf_mac|Macro|Mono_mac)", "Macrophage"), (r"^(moDC|DC\d|MigDC)", "Dendritic_cell"),
         (r"^LC_", "Langerhans"), (r"^Mast", "Mast")]
N_PER_TYPE, CHUNK = 1000, 20000


def map_type(lbl):
    for pat, t in TYPES:
        if re.search(pat, lbl): return t
    return None


def reference():
    cache = OUTW / "deconv_reference.npz"
    if cache.exists():
        z = np.load(cache, allow_pickle=True); return pd.DataFrame(z["P"], index=z["types"], columns=z["genes"]), z["ncell"].item()
    import anndata as ad
    a = ad.read_h5ad(REY, backed="r"); lab = a.obs["full_clustering"].astype(str).values; a.file.close()
    t = np.array([map_type(x) for x in lab], dtype=object)
    rng = np.random.default_rng(0); pick = []
    for ty in sorted({x for x in t if x}):
        idx = np.where(t == ty)[0]; pick.append(rng.choice(idx, min(N_PER_TYPE, len(idx)), replace=False))
    pick = np.sort(np.concatenate(pick))
    with h5py.File(REY, "r") as h:
        M = h["raw"]["X"]; indptr = M["indptr"][:]; n = len(indptr) - 1; ncol = M.attrs["shape"][1]
        rv = h["raw"]["var"]; genes = rv[rv.attrs.get("_index", "_index")][:].astype(str)
        rows = []
        for s in range(0, n, CHUNK):
            e = min(n, s + CHUNK); sel = pick[(pick >= s) & (pick < e)] - s
            if len(sel) == 0: continue
            a_, b_ = indptr[s], indptr[e]
            sub = sp.csr_matrix((M["data"][a_:b_], M["indices"][a_:b_], indptr[s:e + 1] - a_), shape=(e - s, ncol))
            rows.append(sub[sel])
    X = sp.vstack(rows).tocsr(); tot = np.asarray(X.sum(1)).ravel()
    F = sp.diags(1 / tot) @ X
    tp = t[pick]; types = sorted(set(tp))
    P = np.vstack([np.asarray(F[tp == ty].mean(0)).ravel() for ty in types])
    ncell = {ty: int((tp == ty).sum()) for ty in types}
    np.savez(cache, P=P, types=np.array(types), genes=genes, ncell=np.array(ncell, dtype=object))
    return pd.DataFrame(P, index=types, columns=genes), ncell


def markers(P, available):
    P = P.loc[:, [g for g in P.columns if g in available]]
    cp = P * 1e4; out = set()
    for ty in P.index:
        other = cp.drop(ty).mean(0)
        lfc = np.log2((cp.loc[ty] + 0.01) / (other + 0.01))
        ok = (cp.loc[ty] >= 0.5) & (lfc >= 1.5)
        out |= set(lfc[ok].nlargest(60).index)
    return sorted(out)


def read_206391(genes):
    f = h5py.File(vis.H5, "r")
    vname = vis.dec(f["var/gene_name"][:]); pos = {g: i for i, g in enumerate(vname)}
    keep = [g for g in genes if g in pos]; cols = np.array([pos[g] for g in keep])
    o = f["obs"]; cat = o["__categories"]
    sample = vis.dec(cat["sample"][:])[o["sample"][:]]
    patient = cat["patient"][:][o["patient"][:]].astype(str)
    biopsy = vis.dec(cat["biopsy_type"][:])[o["biopsy_type"][:]]
    g = f["layers/matrix"]; indptr = g["indptr"][:]; n = len(indptr) - 1; ng = g.attrs["shape"][1]
    tot = np.zeros(n); sel = []
    for s in range(0, n, 4000):
        e = min(n, s + 4000); a, b = indptr[s], indptr[e]
        m = sp.csr_matrix((g["data"][a:b], g["indices"][a:b], indptr[s:e + 1] - a), shape=(e - s, ng))
        tot[s:e] = np.asarray(m.sum(1)).ravel(); sel.append(m[:, cols].toarray().astype(np.float32))
    pdis = pd.read_csv(c.ROOT / "work" / "GSE206391_patient_disease.tsv", sep="\t", dtype=str).set_index("patient").disease
    meta = pd.DataFrame({"dataset": "GSE206391", "sample": sample, "patient": patient, "total": tot,
                         "biopsy": np.where(biopsy == "LESIONAL", "L", "NL"),
                         "disease": [vis.DIS.get(pdis.get(p, ""), "other") for p in patient],
                         "x": f["obsm/spatial"][:, 0], "y": f["obsm/spatial"][:, 1]})
    meta["unit"] = meta["sample"] + "|" + meta["patient"]
    return pd.DataFrame(np.vstack(sel), columns=keep), meta


def read_197023(genes):
    Xs, metas = [], []
    for name, buf in rep.samples("GSE197023"):
        st, donor = rep.parse("GSE197023", name)
        if st not in ("LS", "NL"): continue
        import io
        with h5py.File(io.BytesIO(buf), "r") as f:
            m = f["matrix"]; shape = m["shape"][:]
            M = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape).T.tocsr()  # spots x genes
            names = np.array([x.decode() for x in m["features/name"][:]])
        pos = {}
        for i, g in enumerate(names): pos.setdefault(g, i)
        X = np.zeros((M.shape[0], len(genes)), dtype=np.float32)
        have = [j for j, g in enumerate(genes) if g in pos]
        X[:, have] = M[:, [pos[genes[j]] for j in have]].toarray()
        smp = name.split("/")[-1]
        Xs.append(X); metas.append(pd.DataFrame({"dataset": "GSE197023", "sample": smp, "patient": donor,
                                                 "total": np.asarray(M.sum(1)).ravel(), "biopsy": "L" if st == "LS" else "NL",
                                                 "disease": "AD", "x": np.nan, "y": np.nan}))
    meta = pd.concat(metas, ignore_index=True); meta["unit"] = meta["sample"] + "|" + meta["patient"]
    return pd.DataFrame(np.vstack(Xs), columns=genes), meta


def deconvolve(Y, P):
    """Y: spots x markers counts; P: types x markers (fractions). Returns spots x types proportions."""
    bulk = Y.sum(0) / Y.sum()
    Pn = P / P.sum(1, keepdims=True)
    w, _ = nnls(Pn.T, bulk)
    fit = Pn.T @ w
    scale = np.clip(bulk / np.maximum(fit, 1e-12), 0.1, 10)
    Ps = Pn * scale; Ps = Ps / Ps.sum(1, keepdims=True)
    wt = 1 / np.sqrt(np.maximum(bulk, 1e-6))
    A = (Ps.T * wt[:, None])
    out = np.zeros((Y.shape[0], P.shape[0]))
    frac = Y / np.maximum(Y.sum(1, keepdims=True), 1)
    for i in range(Y.shape[0]):
        if Y[i].sum() < 50: out[i] = np.nan; continue
        x, _ = nnls(A, frac[i] * wt)
        out[i] = x / x.sum() if x.sum() > 0 else np.nan
    return out


def pcor(a, b, z):
    ra, rb, rz = (stats.rankdata(v) for v in (a, b, z))
    ea = ra - np.polyval(np.polyfit(rz, ra, 1), rz); eb = rb - np.polyval(np.polyfit(rz, rb, 1), rz)
    den = np.sqrt((ea ** 2).sum() * (eb ** 2).sum())
    return float((ea * eb).sum() / den) if den > 0 else np.nan


def paired(df, col, dis):
    d = df[df.disease == dis].groupby(["dataset", "patient", "biopsy"])[col].mean().unstack("biopsy")
    if not {"L", "NL"} <= set(d.columns): return np.nan, np.nan, 0
    d = d.dropna()
    if len(d) < 3: return np.nan, np.nan, len(d)
    return float((d.L - d.NL).mean()), float(stats.ttest_rel(d.L, d.NL).pvalue), len(d)


def main():
    P, ncell = reference()
    print("reference cells per type:", ncell)
    cand, _ = c.candidates()
    f = h5py.File(vis.H5, "r"); vnames = set(vis.dec(f["var/gene_name"][:])); f.close()
    mk = markers(P, vnames)
    print("markers:", len(mk))
    genes = mk + [g for g in cand if g not in mk]
    parts = []
    for reader in (read_206391, read_197023):
        X, meta = reader(genes)
        X = X.reindex(columns=genes)
        Y = X[mk].fillna(0).values
        prop = deconvolve(Y, P[mk].values)
        cand_cols = [g for g in cand if g in X and X[g].notna().all()]
        lg = np.log1p(X[cand_cols].values / meta.total.values[:, None] * 1e4)
        d = pd.concat([meta.reset_index(drop=True), pd.DataFrame(prop, columns=P.index),
                       pd.DataFrame(lg, columns=[f"g_{g}" for g in cand_cols])], axis=1)
        parts.append(d); print(reader.__name__, d.shape, flush=True)
    S = pd.concat(parts, ignore_index=True).dropna(subset=[P.index[0]])
    S.to_parquet(OUTW / "deconv_spots.parquet")
    types = list(P.index)
    comp = S.groupby(["dataset", "unit", "patient", "disease", "biopsy"])[types].mean().reset_index()
    comp.to_csv(c.RES / "deconv_section_composition.tsv", sep="\t", index=False)
    rows = []
    for dis in ["AD", "PSO", "LP"]:
        for ds in ["GSE206391", "GSE197023", "all"]:
            sub = comp if ds == "all" else comp[comp.dataset == ds]
            for t in types:
                fc, p, n = paired(sub, t, dis)
                if n: rows.append(dict(disease=dis, dataset=ds, cell_type=t, mean_L=sub[(sub.disease == dis) & (sub.biopsy == "L")][t].mean(),
                                       mean_NL=sub[(sub.disease == dis) & (sub.biopsy == "NL")][t].mean(),
                                       diff_L_minus_NL=fc, p_paired=p, n_pairs=n))
    lvn = pd.DataFrame(rows).dropna(subset=["p_paired"])
    lvn.to_csv(c.RES / "deconv_celltype_L_vs_NL.tsv", sep="\t", index=False)
    # gene x cell type
    gcols = [x for x in S.columns if x.startswith("g_")]; grow = []
    for gc in gcols:
        gene = gc[2:]; r = {"gene": gene, "key_gene": gene in KEY_GENES}
        cors = {t: [] for t in types}
        for u, d in S.groupby("unit"):
            if (d[gc] > 0).sum() < 20: continue
            for t in types: cors[t].append(pcor(d[gc].values, d[t].values, np.log(d.total.values)))
        mc = {t: np.nanmean(v) for t, v in cors.items() if v}
        r["n_sections"] = max((len(v) for v in cors.values()), default=0)
        if not mc: grow.append(r); continue
        for t in types: r[f"r_{t}"] = mc.get(t)
        top = max(mc, key=mc.get); r["top_celltype_deconv"] = top; r["top_r"] = mc[top]
        dom = S[S[top] >= 0.3]   # spots where the top type contributes >= 30 % of RNA
        r["n_spots_top_type"] = len(dom)
        for dis in ["AD", "PSO"]:
            fc, p, n = paired(dom.assign(v=dom[gc]), "v", dis)
            r[f"{dis}_L_vs_NL_in_{'top'}_type_diff"] = fc; r[f"{dis}_p"] = p; r[f"{dis}_n_pairs"] = n
        grow.append(r)
    gt = pd.DataFrame(grow).sort_values(["key_gene", "top_r"], ascending=False)
    gt.to_csv(c.RES / "deconv_gene_celltype.tsv", sep="\t", index=False)
    figures(S, comp, types)
    pd.set_option("display.width", 250)
    print(lvn[lvn.dataset == "all"].round(3).to_string(index=False))
    print(gt[gt.key_gene][["gene", "top_celltype_deconv", "top_r", "n_sections", "AD_L_vs_NL_in_top_type_diff", "AD_p",
                            "AD_n_pairs", "PSO_L_vs_NL_in_top_type_diff", "PSO_p", "PSO_n_pairs"]].round(3).to_string(index=False))


def figures(S, comp, types):
    cmap = plt.get_cmap("tab20"); col = {t: cmap(i) for i, t in enumerate(types)}
    # 1. mean composition per section, grouped by disease and L / NL
    c2 = comp[comp.disease.isin(["AD", "PSO"])].sort_values(["disease", "biopsy", "dataset", "patient"])
    fig, ax = plt.subplots(figsize=(14, 5)); bottom = np.zeros(len(c2))
    for t in types:
        ax.bar(range(len(c2)), c2[t], bottom=bottom, color=col[t], label=t, width=0.9); bottom += c2[t].values
    ax.set_xticks(range(len(c2)), [f"{a} {b} {p}" for a, b, p in zip(c2.disease, c2.biopsy, c2.patient)], rotation=90, fontsize=6)
    ax.set_ylabel("mean proportion (RNA)"); ax.legend(fontsize=6, ncol=2, bbox_to_anchor=(1, 1), loc="upper left")
    ax.set_title("Visium deconvolution (Reynolds 2021 reference): composition per section; GSE206391 + GSE197023", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "deconv_composition_sections.png", dpi=120); plt.close(fig)
    # 2. maps of selected types: one AD and one PSO patient, NL vs L
    show = ["KC_basal", "KC_differentiated", "Fibroblast", "T_helper", "T_cytotoxic", "Dendritic_cell", "Macrophage", "Mast"]
    g = S[S.dataset == "GSE206391"]
    for dis, pat in [("AD", "8"), ("PSO", "13")]:
        d0 = g[(g.disease == dis) & (g.patient == pat)]
        if d0.empty: continue
        secs = [d0[d0.biopsy == b].groupby("sample").size().idxmax() for b in ["NL", "L"]]
        fig, ax = plt.subplots(2, len(show), figsize=(2.2 * len(show), 5))
        for i, sec in enumerate(secs):
            d = d0[d0["sample"] == sec]
            for j, t in enumerate(show):
                a = ax[i, j]; a.scatter(d.x, -d.y, c=d[t], s=3, cmap="magma", vmin=0, vmax=max(0.05, d0[t].quantile(.99)), linewidths=0)
                a.set_aspect("equal"); a.axis("off"); a.set_title(f"{t}\n{['NL', 'L'][i]}", fontsize=7)
        fig.suptitle(f"GSE206391 {dis} patient {pat}: deconvolved cell-type proportions", fontsize=9)
        fig.tight_layout(); fig.savefig(FIG / f"deconv_maps_{dis}.png", dpi=120); plt.close(fig)
        # 3. scatterpie for the lesional section
        d = d0[d0["sample"] == secs[1]]
        fig, ax = plt.subplots(figsize=(8, 8)); patches, colors = [], []
        r = 0.5 * np.median(np.diff(np.sort(d.x.unique()))) if d.x.nunique() > 1 else 50
        for x, y, *pr in d[["x", "y"] + types].itertuples(index=False):
            a0 = 0
            for t, v in zip(types, pr):
                if v <= 0.01: continue
                patches.append(Wedge((x, -y), r * 1.6, a0, a0 + 360 * v)); colors.append(col[t]); a0 += 360 * v
        pc = PatchCollection(patches, facecolors=colors, linewidths=0); ax.add_collection(pc)
        ax.set_xlim(d.x.min() - 3 * r, d.x.max() + 3 * r); ax.set_ylim(-d.y.max() - 3 * r, -d.y.min() + 3 * r)
        ax.set_aspect("equal"); ax.axis("off")
        ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=col[t]) for t in types], labels=types, fontsize=7,
                  bbox_to_anchor=(1, 1), loc="upper left")
        ax.set_title(f"GSE206391 {dis} patient {pat}, lesional section {secs[1]}: spot composition", fontsize=9)
        fig.tight_layout(); fig.savefig(FIG / f"deconv_scatterpie_{dis}.png", dpi=120); plt.close(fig)


if __name__ == "__main__":
    main()

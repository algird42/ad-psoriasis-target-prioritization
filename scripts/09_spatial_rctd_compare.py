"""Step 9i: summarise RCTD weights and compare them with the NNLS deconvolution (sensitivity analysis).

Inputs: work/spatial/rctd/out/*_weights.tsv (09d_deconv_rctd.R), work/spatial/deconv_spots.parquet (09_spatial_deconv.py).
Same downstream statistics as for NNLS:
  composition per section; L vs NL paired over patients (dataset x patient, replicate sections averaged);
  per gene: depth-partial Spearman r with each type's weight across spots (mean over sections with >= 20 detecting
  spots), top type, and L vs NL of the gene inside spots where its top type has weight >= 0.3.
Comparison: per cell type, Pearson r of RCTD vs NNLS weights over the shared spots; L vs NL for both methods;
top cell type per key gene for both methods.
Outputs: results/deconv_rctd_section_composition.tsv, deconv_rctd_celltype_L_vs_NL.tsv, deconv_rctd_gene_celltype.tsv,
         deconv_rctd_vs_nnls.tsv, figures/deconv_rctd_maps_{AD,PSO}.png, figures/deconv_rctd_vs_nnls.png
"""
import importlib.util
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load(name):
    s = importlib.util.spec_from_file_location(name, __file__.replace("09_spatial_rctd_compare.py", f"{name}.py"))
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


d = load("09_spatial_deconv")
RD = d.OUTW / "rctd"
COMPARE_GENES = ["CCR7", "FLG", "OVOL1", "PPIF", "IL18R1", "IL1RL1", "GATA3", "IL2RA", "IL23R", "TNFAIP3", "IL18RAP", "TUBG1"]


def load_rctd():
    parts = []
    for f in sorted((RD / "out").glob("*_weights.tsv")):
        u = f.name[:-len("_weights.tsv")]
        w = pd.read_csv(f, sep="\t"); sp = pd.read_csv(RD / f"{u}_spots.tsv", sep="\t", dtype={"patient": str})
        parts.append(sp.merge(w, on="spot"))
    return pd.concat(parts, ignore_index=True)


def gene_stats(S, types, gcols, top_w=0.3):
    rows = []
    for gc in gcols:
        gene = gc[2:]; r = {"gene": gene}
        cors = {t: [] for t in types}
        for u, dd in S.groupby("unit"):
            if (dd[gc] > 0).sum() < 20: continue
            for t in types: cors[t].append(d.pcor(dd[gc].values, dd[t].values, np.log(dd.total.values)))
        mc = {t: np.nanmean(v) for t, v in cors.items() if v}
        r["n_sections"] = max((len(v) for v in cors.values()), default=0)
        if mc:
            for t in types: r[f"r_{t}"] = mc.get(t)
            top = max(mc, key=mc.get); r["top_celltype"] = top; r["top_r"] = mc[top]
            dom = S[S[top] >= top_w]; r["n_spots_top_type"] = len(dom)
            for dis in ["AD", "PSO"]:
                fc, p, n = d.paired(dom.assign(v=dom[gc]), "v", dis)
                r[f"{dis}_L_vs_NL_in_top_type_diff"] = fc; r[f"{dis}_p"] = p; r[f"{dis}_n_pairs"] = n
        rows.append(r)
    return pd.DataFrame(rows)


def lvn(comp, types):
    rows = []
    for dis in ["AD", "PSO", "LP"]:
        for t in types:
            fc, p, n = d.paired(comp, t, dis)
            if n: rows.append(dict(disease=dis, cell_type=t, mean_L=comp[(comp.disease == dis) & (comp.biopsy == "L")][t].mean(),
                                   mean_NL=comp[(comp.disease == dis) & (comp.biopsy == "NL")][t].mean(),
                                   diff_L_minus_NL=fc, p_paired=p, n_pairs=n))
    return pd.DataFrame(rows, columns=["disease", "cell_type", "mean_L", "mean_NL", "diff_L_minus_NL", "p_paired", "n_pairs"])


def main():
    R = load_rctd()
    N = pd.read_parquet(d.OUTW / "deconv_spots.parquet")
    n206 = int((N.dataset == "GSE206391").sum() and N.index[N.dataset == "GSE197023"].min())  # first GSE197023 global row
    N["spot"] = np.where(N.dataset == "GSE206391", "GSE206391_" + N.index.astype(str),
                         "GSE197023_" + (N.index - n206).astype(str))
    types = [c for c in R.columns if c in N.columns and c not in ("x", "y", "total")
             and c not in ("dataset", "sample", "patient", "biopsy", "disease", "unit", "spot", "row")]
    gcols = [c for c in N.columns if c.startswith("g_")]
    # attach gene expression (same spots) to RCTD weights
    S = R.merge(N[["spot"] + gcols + [t for t in types]].rename(columns={t: f"nnls_{t}" for t in types}), on="spot", how="inner")
    print("RCTD spots:", len(R), "| matched to NNLS:", len(S), "| sections:", R.unit.nunique())
    comp = S.groupby(["dataset", "unit", "patient", "disease", "biopsy"])[types].mean().reset_index()
    comp.to_csv(d.c.RES / "deconv_rctd_section_composition.tsv", sep="\t", index=False)
    l_r = lvn(comp, types); l_r.to_csv(d.c.RES / "deconv_rctd_celltype_L_vs_NL.tsv", sep="\t", index=False)
    g_r = gene_stats(S, types, gcols); g_r.to_csv(d.c.RES / "deconv_rctd_gene_celltype.tsv", sep="\t", index=False)
    # NNLS on the same spots, for a like-for-like comparison
    Sn = S.drop(columns=types).rename(columns={f"nnls_{t}": t for t in types})
    compn = Sn.groupby(["dataset", "unit", "patient", "disease", "biopsy"])[types].mean().reset_index()
    l_n = lvn(compn, types)
    g_n = gene_stats(Sn[Sn.columns], types, [g for g in gcols if g[2:] in COMPARE_GENES])
    rows = []
    for t in types:
        a, b = S[t].values, S[f"nnls_{t}"].values
        rows.append(dict(section="per_spot_weight_correlation", item=t, rctd=float(np.mean(a)), nnls=float(np.mean(b)),
                         value=float(np.corrcoef(a, b)[0, 1])))
    for dis in ["AD", "PSO"]:
        for t in types:
            x = l_r[(l_r.disease == dis) & (l_r.cell_type == t)]; y = l_n[(l_n.disease == dis) & (l_n.cell_type == t)]
            if len(x) and len(y):
                rows.append(dict(section=f"L_vs_NL_{dis}", item=t, rctd=x.diff_L_minus_NL.iloc[0], rctd_p=x.p_paired.iloc[0],
                                 nnls=y.diff_L_minus_NL.iloc[0], nnls_p=y.p_paired.iloc[0], n_pairs=x.n_pairs.iloc[0]))
    gr = g_r.set_index("gene"); gn = g_n.set_index("gene")
    for g in COMPARE_GENES:
        if g in gr.index:
            rows.append(dict(section="gene_top_celltype", item=g, rctd=gr.loc[g].get("top_celltype"), rctd_r=gr.loc[g].get("top_r"),
                             nnls=gn.loc[g].get("top_celltype") if g in gn.index else None,
                             nnls_r=gn.loc[g].get("top_r") if g in gn.index else None,
                             AD_diff_rctd=gr.loc[g].get("AD_L_vs_NL_in_top_type_diff"), AD_p_rctd=gr.loc[g].get("AD_p"),
                             PSO_diff_rctd=gr.loc[g].get("PSO_L_vs_NL_in_top_type_diff"), PSO_p_rctd=gr.loc[g].get("PSO_p")))
    cmp_ = pd.DataFrame(rows); cmp_.to_csv(d.c.RES / "deconv_rctd_vs_nnls.tsv", sep="\t", index=False)
    figures(S, comp, types)
    pd.set_option("display.width", 250)
    print(cmp_.round(3).to_string(index=False))


def figures(S, comp, types):
    fig, ax = plt.subplots(4, 4, figsize=(12, 12))
    for a, t in zip(ax.ravel(), types):
        sub = S.sample(min(len(S), 20000), random_state=0)
        a.scatter(sub[f"nnls_{t}"], sub[t], s=1, alpha=0.2)
        a.set_title(f"{t}  r={np.corrcoef(S[t], S[f'nnls_{t}'])[0, 1]:.2f}", fontsize=8)
        a.set_xlabel("NNLS", fontsize=7); a.set_ylabel("RCTD", fontsize=7)
    fig.suptitle("Per-spot cell-type weights: RCTD (full mode) vs NNLS", fontsize=10)
    fig.tight_layout(); fig.savefig(d.FIG / "deconv_rctd_vs_nnls.png", dpi=110); plt.close(fig)
    show = ["KC_basal", "KC_differentiated", "Fibroblast", "T_helper", "T_cytotoxic", "Dendritic_cell", "Macrophage", "Mast"]
    g = S[S.dataset == "GSE206391"]
    for dis, pat in [("AD", "8"), ("PSO", "13")]:
        d0 = g[(g.disease == dis) & (g.patient.astype(str) == pat)]
        if d0.empty: continue
        secs = [d0[d0.biopsy == b].groupby("sample").size().idxmax() for b in ["NL", "L"]]
        fig, ax = plt.subplots(2, len(show), figsize=(2.2 * len(show), 5))
        for i, sec in enumerate(secs):
            dd = d0[d0["sample"] == sec]
            for j, t in enumerate(show):
                a = ax[i, j]; a.scatter(dd.x, -dd.y, c=dd[t], s=3, cmap="magma", vmin=0, vmax=max(0.05, d0[t].quantile(.99)), linewidths=0)
                a.set_aspect("equal"); a.axis("off"); a.set_title(f"{t}\n{['NL', 'L'][i]}", fontsize=7)
        fig.suptitle(f"GSE206391 {dis} patient {pat}: RCTD cell-type weights", fontsize=9)
        fig.tight_layout(); fig.savefig(d.FIG / f"deconv_rctd_maps_{dis}.png", dpi=120); plt.close(fig)


if __name__ == "__main__":
    main()

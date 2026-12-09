"""Step 9a: Visium validation of candidates in GSE206391 (Schaebitz 2022; AD, psoriasis, lichen planus; L / NL).

Input: GSE206391_Preprocessed_data.h5 (AnnData on disk; counts in layers/matrix, CSR). Read with h5py in
row chunks; only candidate + marker gene columns are kept (constant, small memory).
Sample metadata (disease, lesional / non lesional, patient) from GEO (work/GSE206391_samples.tsv).
Per spot: log1p(CP10k). Signatures = mean of z-scored marker genes (09_spatial_common.SIGNATURES).
 (a) zone / cell-type localisation: Spearman r(gene, signature) across spots within each section,
     averaged over sections where the gene is detected in >= 20 spots.
 (b) lesional vs non-lesional: pseudobulk per section (log2 CPM), replicate sections averaged per
     patient x biopsy type; paired t-test over patients with both (per disease).
 (c) AD vs psoriasis (lesional): Welch t-test on patient-level pseudobulk.
Outputs: results/spatial_visium_GSE206391.tsv, work/spatial/GSE206391_spots.parquet (genes + signatures, for maps)
"""
import importlib.util
import h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats

spec = importlib.util.spec_from_file_location("c", __file__.replace("09_spatial_visium.py", "09_spatial_common.py"))
c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)
H5 = c.SP / "GSE206391" / "GSE206391_Preprocessed_data.h5"
OUTW = c.ROOT / "work" / "spatial"; OUTW.mkdir(parents=True, exist_ok=True)
DIS = {"atopic dermatitis": "AD", "psoriasis": "PSO", "lichen planus": "LP"}


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a])


def pcor(a, b, z):
    """Spearman partial correlation of a and b given z (spot depth), via rank residuals."""
    ra, rb, rz = (stats.rankdata(v) for v in (a, b, z))
    res = lambda y: y - np.polyval(np.polyfit(rz, y, 1), rz)
    ea, eb = res(ra), res(rb)
    den = np.sqrt((ea ** 2).sum() * (eb ** 2).sum())
    return float((ea * eb).sum() / den) if den > 0 else np.nan


def main():
    genes, gid = c.candidates()
    markers = sorted({g for v in c.SIGNATURES.values() for g in v})
    f = h5py.File(H5, "r")
    vname = dec(f["var/gene_name"][:]); vid = dec(f["var/gene_id"][:])
    want = {}
    for g in genes + markers:
        hit = np.where(vid == gid.get(g, "-"))[0]
        if len(hit) == 0: hit = np.where(vname == g)[0]
        if len(hit): want[g] = int(hit[0])
    cols = np.array(list(want.values())); names = list(want.keys())
    print("candidates in Visium:", sum(g in want for g in genes), "/", len(genes), "| markers:", sum(g in want for g in markers))
    o = f["obs"]; cat = o["__categories"]
    sample = dec(cat["sample"][:])[o["sample"][:]]
    # disease per patient (GEO characteristics; patients only listed on mixed-disease slides are excluded)
    pdis = pd.read_csv(c.ROOT / "work" / "GSE206391_patient_disease.tsv", sep="\t", dtype=str).set_index("patient").disease
    patient = cat["patient"][:][o["patient"][:]].astype(str)
    biopsy = dec(cat["biopsy_type"][:])[o["biopsy_type"][:]]
    # stream CSR rows: total counts per spot + selected columns
    g = f["layers/matrix"]; indptr = g["indptr"][:]; n = len(indptr) - 1; ng = g.attrs["shape"][1]
    tot = np.zeros(n); sel = []
    step = 4000
    for s in range(0, n, step):
        e = min(n, s + step); a, b = indptr[s], indptr[e]
        m = sp.csr_matrix((g["data"][a:b], g["indices"][a:b], indptr[s:e + 1] - a), shape=(e - s, ng))
        tot[s:e] = np.asarray(m.sum(1)).ravel(); sel.append(m[:, cols].toarray().astype(np.float32))
    X = np.vstack(sel); del sel
    spots = pd.DataFrame(np.log1p(X / tot[:, None] * 1e4), columns=names)
    spots["sample"] = sample; spots["total"] = tot
    spots["patient"] = patient; spots["biopsy"] = np.where(biopsy == "LESIONAL", "lesional", "non lesional")
    spots["disease"] = [DIS.get(pdis.get(p, ""), "other") for p in patient]
    spots["unit"] = spots["sample"] + "|" + spots["patient"]   # section x patient (some slides hold several patients)
    spots["x"], spots["y"] = f["obsm/spatial"][:, 0], f["obsm/spatial"][:, 1]
    # signatures: mean z-score of markers, z within section
    for sig, mk in c.SIGNATURES.items():
        mk = [m for m in mk if m in spots]
        z = spots.groupby("sample")[mk].transform(lambda v: (v - v.mean()) / (v.std() + 1e-9))
        spots[sig] = z.mean(1)
    spots.to_parquet(OUTW / "GSE206391_spots.parquet")
    cand = [x for x in genes if x in spots]
    rows = []
    sigs = list(c.SIGNATURES)
    for gene in cand:
        r = {"gene": gene}
        # (a) localisation
        cors = {s: [] for s in sigs}
        for smp, d in spots.groupby("unit"):
            if (d[gene] > 0).sum() < 20: continue
            for s in sigs:
                if gene in c.SIGNATURES[s]: continue
                cors[s].append(pcor(d[gene].values, d[s].values, np.log(d["total"].values)))
        mc = {s: np.nanmean(v) for s, v in cors.items() if v}
        r["n_sections_detected"] = max((len(v) for v in cors.values()), default=0)
        r["pct_spots_detected"] = round(100 * (spots[gene] > 0).mean(), 2)
        for s in sigs: r[f"r_{s}"] = mc.get(s, np.nan)
        zones = {s: mc[s] for s in c.ZONES if s in mc}
        cells = {s: mc[s] for s in sigs if s in mc and s not in c.ZONES}
        r["top_zone"] = max(zones, key=zones.get) if zones else None
        # melanocyte / sweat-gland signatures are sparse and co-localise with the basal layer: kept as r_ columns,
        # not used for the top call
        mc2 = {k: v for k, v in mc.items() if k not in ("melanocytes", "sweat_gland")}
        r["top_signature"] = max(mc2, key=mc2.get) if mc2 else None
        # (b)(c) pseudobulk: log2 CPM per section from counts
        rows.append(r)
    res = pd.DataFrame(rows).set_index("gene")
    # pseudobulk counts per section
    cnt = pd.DataFrame(X, columns=names)[cand]; cnt["unit"] = spots["unit"].values
    pb = cnt.groupby("unit").sum(); pb_tot = pd.Series(tot).groupby(spots["unit"].values).sum()
    lcpm = np.log2(pb.div(pb_tot, axis=0) * 1e6 + 1)
    um = spots.drop_duplicates("unit").set_index("unit")[["disease", "biopsy", "patient"]]
    lcpm = lcpm.join(um).rename(columns={"disease": "dis", "biopsy": "tissue_type"})
    pat = lcpm.groupby(["dis", "patient", "tissue_type"])[cand].mean().reset_index()
    for d in ["AD", "PSO", "LP"]:
        L = pat[(pat.dis == d) & (pat.tissue_type == "lesional")].set_index("patient")[cand]
        N = pat[(pat.dis == d) & (pat.tissue_type == "non lesional")].set_index("patient")[cand]
        both = L.index.intersection(N.index)
        dd = L.loc[both] - N.loc[both]
        res[f"{d}_log2FC_L_vs_NL"] = dd.mean()
        res[f"{d}_p_paired"] = [stats.ttest_rel(L.loc[both, x], N.loc[both, x]).pvalue if len(both) >= 3 else np.nan for x in cand]
        res[f"{d}_n_pairs"] = len(both)
    La = pat[(pat.dis == "AD") & (pat.tissue_type == "lesional")][cand]
    Lp = pat[(pat.dis == "PSO") & (pat.tissue_type == "lesional")][cand]
    res["AD_vs_PSO_lesional_log2FC"] = La.mean() - Lp.mean()
    res["AD_vs_PSO_p"] = [stats.ttest_ind(La[x], Lp[x], equal_var=False).pvalue for x in cand]
    res["n_AD_L_patients"], res["n_PSO_L_patients"] = len(La), len(Lp)
    res.reset_index().to_csv(c.RES / "spatial_visium_GSE206391.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(res[["top_zone", "top_signature", "pct_spots_detected", "AD_log2FC_L_vs_NL", "AD_p_paired", "PSO_log2FC_L_vs_NL",
               "PSO_p_paired", "AD_vs_PSO_lesional_log2FC", "AD_vs_PSO_p"]].round(3).sort_values("AD_p_paired").to_string())
    pat.to_csv(OUTW / "GSE206391_pseudobulk_patient.tsv", sep="\t", index=False)
    print("pairs:", res[["AD_n_pairs", "PSO_n_pairs", "LP_n_pairs"]].iloc[0].to_dict(), "missing genes:", sorted(set(genes) - set(cand)))


if __name__ == "__main__":
    main()

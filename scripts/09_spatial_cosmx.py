"""Step 9b: CosMx 6K (GSE314158; psoriasis TMA, 7 patients paired lesional (LS) / non-lesional (NL)).
FOVs of the kidney / liver reference cores on the same slide are excluded (only psoriasis FOVs, from GEO titles).

Reads only the needed gene columns of exprMat (pandas usecols). Cell typing: the AtomX InSituType clusters
(semi-supervised, 'Derma_Skin' run) are labelled by the marker signature with the highest mean z-score
(09_spatial_common.SIGNATURES), so each cluster gets one cell-type label. Expression: log1p(counts / total * 1000).
Per candidate: in panel?, top cell type (mean expression), detection; LS vs NL pseudobulk per patient
(overall and within the gene's top cell type), paired t-test over the 7 patients.
Output: results/spatial_cosmx_GSE314158.tsv, work/spatial/cosmx_cells.parquet
"""
import importlib.util
import numpy as np, pandas as pd
from scipy import stats

spec = importlib.util.spec_from_file_location("c", __file__.replace("09_spatial_cosmx.py", "09_spatial_common.py"))
c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)
D = c.SP / "GSE314158"; PFX = "GSE314158_Cx009_S1_TMA2_CJ_6k_CSPI_Sk_250606"
CL = "RNA_Derma_Skin_RNA_sup_semisup_Cell.Typing.InSituType.1_1_clusters"


def main():
    genes, _ = c.candidates()
    header = pd.read_csv(D / f"{PFX}_exprMat_file.csv.gz", nrows=0).columns
    markers = sorted({g for v in c.SIGNATURES.values() for g in v})
    use = ["fov", "cell_ID"] + [g for g in dict.fromkeys(genes + markers) if g in header]
    ctrl = [x for x in header if x.lower().startswith(("negative", "systemcontrol", "falsecode", "negprb"))]
    gcols = [x for x in header if x not in ("fov", "cell_ID") and x not in ctrl]  # total = gene probes only
    negc = [x for x in ctrl if x.lower().startswith(("negative", "negprb"))]
    # total counts per cell need all genes: read in row chunks, keep only the sum
    tot = []
    for ch in pd.read_csv(D / f"{PFX}_exprMat_file.csv.gz", chunksize=20000):
        tot.append(pd.DataFrame({"fov": ch.fov, "cell_ID": ch.cell_ID, "total": ch[gcols].sum(1),
                                 "neg_mean": ch[negc].mean(1)}))
    tot = pd.concat(tot)
    x = pd.read_csv(D / f"{PFX}_exprMat_file.csv.gz", usecols=use).merge(tot, on=["fov", "cell_ID"])
    meta = pd.read_csv(D / f"{PFX}_metadata_file.csv.gz", usecols=["fov", "cell_ID", CL, "CenterX_global_px", "CenterY_global_px"])
    x = x.merge(meta, on=["fov", "cell_ID"]).query("total >= 20 and cell_ID > 0")
    fov = pd.read_csv(c.ROOT / "work" / "GSE314158_fov.tsv", sep="\t")
    x = x.merge(fov[["fov", "patient", "status"]], on="fov")  # inner join: psoriasis FOVs only
    gl = [g for g in use[2:]]
    lx = np.log1p(x[gl].div(x.total, axis=0) * 1000)
    # per-cell typing: signature = mean log-expression of its markers, z-scored across cells; argmax,
    # "unassigned" if the best z < 0.5 (6K panel counts are low, cluster labels were not interpretable)
    sig = pd.DataFrame({s: lx[[m for m in mk if m in lx]].mean(1) for s, mk in c.SIGNATURES.items()
                        if s not in ("Th2_signature", "Th17_signature", "immune_infiltrate") and any(m in lx for m in mk)})
    sz = (sig - sig.mean()) / (sig.std() + 1e-9)
    x["cell_type"] = np.where(sz.max(1) >= 0.5, sz.idxmax(1), "unassigned")
    lab = x.groupby(CL).cell_type.agg(lambda v: v.value_counts().index[0])
    print("clusters -> cell type:", lab.to_dict()); print(x.cell_type.value_counts().to_dict())
    lx["cell_type"] = x.cell_type.values
    x[["fov", "cell_ID", "patient", "status", "cell_type", "CenterX_global_px", "CenterY_global_px"] + gl].to_parquet(
        c.ROOT / "work" / "spatial" / "cosmx_cells.parquet")
    rows = []
    for g in genes:
        r = {"gene": g, "in_cosmx_panel": g in gl}
        if g in gl:
            bg = x.neg_mean.mean(); r["cosmx_mean_count"] = x[g].mean(); r["cosmx_neg_probe_mean"] = bg
            r["cosmx_above_background"] = bool(x[g].mean() > 2 * bg)
            r["cosmx_reliable"] = bool(x[g].mean() > 3 * bg)  # LS vs NL of near-background genes is a depth artefact
            m = lx[lx.cell_type != "unassigned"].groupby("cell_type")[g].mean(); fr = (x[g] > 0).groupby(x.cell_type).mean()
            top = m.idxmax(); r.update(cosmx_top_celltype=top, cosmx_top_mean=m.max(), cosmx_top_frac=fr[top],
                                       cosmx_celltype_means="; ".join(f"{k}:{v:.3f}" for k, v in m.sort_values(ascending=False).head(4).items()))
            for scope, sub in [("all", x), ("topcell", x[x.cell_type == top])]:
                agg = sub.groupby(["patient", "status"])[[g, "total"]].sum()
                pb = np.log2(agg[g] / agg["total"] * 1e6 + 1).unstack()
                if {"LS", "NL"} <= set(pb.columns):
                    pp = pb[["LS", "NL"]].dropna()
                    r[f"PSO_log2FC_LS_vs_NL_{scope}"] = (pp.LS - pp.NL).mean()
                    r[f"PSO_p_{scope}"] = stats.ttest_rel(pp.LS, pp.NL).pvalue if len(pp) >= 3 else np.nan
                    r["n_pairs"] = len(pp)
        rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv(c.RES / "spatial_cosmx_GSE314158.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(res[res.in_cosmx_panel].drop(columns=["cosmx_celltype_means"]).round(3).sort_values("PSO_p_all").to_string(index=False))
    print("not in panel:", ", ".join(res[~res.in_cosmx_panel].gene))


if __name__ == "__main__":
    main()

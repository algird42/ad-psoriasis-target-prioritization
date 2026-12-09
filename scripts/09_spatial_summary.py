"""Step 9e: merge spatial results into results/spatial_candidates.tsv and draw expression maps.

Sources: spatial_visium_GSE206391.tsv (zones, L vs NL, AD vs PSO), spatial_visium_replication.tsv
(GSE197023 AD, GSE202011 / GSE225475 psoriasis), spatial_cosmx_GSE314158.tsv (psoriasis, cell level),
spatial_xenium_healthy.tsv (healthy reference).
Per disease: mean log2FC over the Visium sets, n sets with nominal p < 0.05 up / down, and a direction-consistency flag.
Caveat recorded in the table: bulk L vs NL in Visium partly reflects tissue composition (thicker epidermis,
denser infiltrate in lesions), not only per-cell regulation.
Maps: results/figures/spatial_*.png (GSE206391 spots, one AD and one psoriasis patient, L vs NL sections).
"""
import importlib.util
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

spec = importlib.util.spec_from_file_location("c", __file__.replace("09_spatial_summary.py", "09_spatial_common.py"))
c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)
FIG = c.RES / "figures"; FIG.mkdir(exist_ok=True)


def merge():
    v = pd.read_csv(c.RES / "spatial_visium_GSE206391.tsv", sep="\t")
    r = pd.read_csv(c.RES / "spatial_visium_replication.tsv", sep="\t")
    cx = pd.read_csv(c.RES / "spatial_cosmx_GSE314158.tsv", sep="\t")
    xe = pd.read_csv(c.RES / "spatial_xenium_healthy.tsv", sep="\t")
    d = (v.rename(columns={"top_zone": "top_zone_visium", "top_signature": "top_signature_visium"})
         .merge(r, on="gene", how="outer").merge(cx, on="gene", how="outer").merge(xe, on="gene", how="outer"))
    sets = {"AD": [("AD_log2FC_L_vs_NL", "AD_p_paired"), ("GSE197023_AD_log2FC_L_vs_NL", "GSE197023_AD_p_paired")],
            "PSO": [("PSO_log2FC_L_vs_NL", "PSO_p_paired"), ("GSE202011_PSO_log2FC_L_vs_NL", "GSE202011_PSO_p_paired"),
                    ("GSE225475_PSO_log2FC_L_vs_healthy", "GSE225475_PSO_p_welch")]}
    for dis, cols in sets.items():
        fc = d[[a for a, _ in cols]]; p = d[[b for _, b in cols]].values
        d[f"{dis}_spatial_mean_log2FC"] = fc.mean(1)
        d[f"{dis}_spatial_n_sets"] = fc.notna().sum(1)
        d[f"{dis}_spatial_n_up_p05"] = ((fc.values > 0) & (p < 0.05)).sum(1)
        d[f"{dis}_spatial_n_down_p05"] = ((fc.values < 0) & (p < 0.05)).sum(1)
        sgn = np.sign(fc.where(fc.abs() > 0.1))
        d[f"{dis}_spatial_consistent"] = sgn.nunique(axis=1).eq(1) & sgn.notna().sum(1).ge(2)
    # CosMx (psoriasis) only where the probe is clearly above negative-probe background
    d["PSO_cosmx_log2FC_LS_vs_NL"] = d.PSO_log2FC_LS_vs_NL_all.where(d.cosmx_reliable == True)
    d["PSO_cosmx_p"] = d.PSO_p_all.where(d.cosmx_reliable == True)
    d["flag_low_detection_visium"] = d.pct_spots_detected < 1
    d["note"] = "Visium L vs NL partly reflects tissue composition (epidermal thickening, infiltrate density)"
    first = ["gene", "top_zone_visium", "top_signature_visium", "pct_spots_detected", "AD_spatial_mean_log2FC",
             "AD_spatial_n_up_p05", "AD_spatial_n_down_p05", "AD_spatial_n_sets", "AD_spatial_consistent",
             "PSO_spatial_mean_log2FC", "PSO_spatial_n_up_p05", "PSO_spatial_n_down_p05", "PSO_spatial_n_sets",
             "PSO_spatial_consistent", "AD_vs_PSO_lesional_log2FC", "AD_vs_PSO_p", "in_cosmx_panel", "cosmx_reliable",
             "cosmx_top_celltype", "PSO_cosmx_log2FC_LS_vs_NL", "PSO_cosmx_p", "in_xenium_panel", "xenium_top_celltype",
             "flag_low_detection_visium"]
    d = d[first + [x for x in d.columns if x not in first]]
    d.to_csv(c.RES / "spatial_candidates.tsv", sep="\t", index=False)
    return d


def maps():
    s = pd.read_parquet(c.ROOT / "work" / "spatial" / "GSE206391_spots.parquet")
    for dis, genes in [("AD", ["IL18R1", "IL1RL1", "OVOL1", "FLG"]), ("PSO", ["IL23R", "TNFAIP3", "IL18R1", "FLG"])]:
        sub = s[s.disease == dis]
        both = sub.groupby("patient").biopsy.nunique(); pat = both[both == 2].index
        # the patient with the most spots among those with both L and NL
        p = sub[sub.patient.isin(pat)].groupby("patient").size().idxmax()
        secs = [sub[(sub.patient == p) & (sub.biopsy == b)].groupby("sample").size().idxmax() for b in ["non lesional", "lesional"]]
        fig, ax = plt.subplots(len(genes), 2, figsize=(7, 3.2 * len(genes)))
        for i, g in enumerate(genes):
            if g not in s: continue
            vmax = max(np.percentile(sub[g], 99.5), 0.5)
            for j, (sec, lab) in enumerate(zip(secs, ["non-lesional", "lesional"])):
                d = s[(s["sample"] == sec) & (s.patient == p)]
                a = ax[i, j]; a.scatter(d.x, -d.y, c=d[g], s=6, cmap="viridis", vmin=0, vmax=vmax, linewidths=0)
                a.set_title(f"{g} — {lab}", fontsize=9); a.set_aspect("equal"); a.axis("off")
        fig.suptitle(f"GSE206391 Visium, {dis} patient {p}: log1p(CP10k)", fontsize=10)
        fig.tight_layout(); fig.savefig(FIG / f"spatial_{dis}_maps.png", dpi=110); plt.close(fig)
        print("map", dis, "patient", p, secs)


if __name__ == "__main__":
    d = merge()
    pd.set_option("display.width", 250)
    print(d[["gene", "top_zone_visium", "top_signature_visium", "AD_spatial_mean_log2FC", "AD_spatial_n_up_p05",
             "AD_spatial_n_down_p05", "PSO_spatial_mean_log2FC", "PSO_spatial_n_up_p05", "PSO_spatial_n_down_p05",
             "cosmx_top_celltype", "cosmx_reliable", "xenium_top_celltype"]].round(2).to_string(index=False))
    maps()

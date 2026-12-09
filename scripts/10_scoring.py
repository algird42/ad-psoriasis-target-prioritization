"""Step 10: integrated target-priority score per gene x disease (AD, psoriasis).

Ranked set per disease: coloc.bf_bf candidates (candidate_genes_v2, tier1/2) + tier3-only colocalised genes
+ IL13 / OVOL1 / PPP6R1 where they have any genetic evidence for that disease.
Components, each in [0, 1]:
  genetics      max PP.H4 in tier1/2 contexts; tier3-only -> 0.5 x max PP.H4 tier3; ubiquitous eQTL -> x 0.5
  mr_pqtl       mean of  mr   (FDR < 0.05 & robust [>=2 SNPs, random-effects p < 0.05, not imprecise] = 1;
                               FDR < 0.05 but single SNP / not robust = 0.5;
                               significant but pQTL coloc points to distinct variants (H3 > 0.5, H4 < 0.5) = 0.25)
                     and   pqtl_coloc (max PP.H4 pQTL x GWAS, FinnGen Olink / SomaScan)
  scrna         0.5 x expressed in skin (Reynolds or Broad) + 0.5 x up in lesional skin for that disease
  spatial       0.5 x lesional change (nominal p < 0.05 up in >= 1 Visium set and mean log2FC > 0 = 1;
                      mean log2FC > 0.3 = 0.5; significant down = 0.5 [disease-relevant change]; else 0)
                + 0.5 x localisation (detected in >= 1 % of Visium spots in epidermis / immune infiltrate = 1,
                      dermis / vessels = 0.5, not detected = 0)
  druggability  direct (<= 5-gene mechanism), non-withdrawn clinical drug whose action matches the needed direction = 1
                (inhibit by default; activate only if robust MR says protective);
                otherwise structural tractability SM and/or AB = 0.7; other = 0.3. LOEUF < 0.35 = safety flag only.
                Known clinical failures are kept (mechanism-level evidence) and shown in clinical_note.
Missing data count as 0 (not measured = no support); flags show which components were not measurable.
Default weights: genetics 0.30, mr_pqtl 0.20, scrna 0.15, spatial 0.15, druggability 0.20.
Sensitivity: genetics only; without druggability (renormalised); equal weights. Rank changes + top-10 stability.
Outputs: results/priority_AD.tsv, priority_PSO.tsv, shared_targets.tsv, priority_sensitivity.tsv,
         results/figures/priority_heatmap.png
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]; RES = ROOT / "results"; FIG = RES / "figures"; FIG.mkdir(exist_ok=True)
COMP = ["genetics", "mr_pqtl", "scrna", "spatial", "druggability"]
WEIGHTS = {"default": dict(genetics=.30, mr_pqtl=.20, scrna=.15, spatial=.15, druggability=.20),
           "genetics_only": dict(genetics=1, mr_pqtl=0, scrna=0, spatial=0, druggability=0),
           "no_druggability": dict(genetics=.375, mr_pqtl=.25, scrna=.1875, spatial=.1875, druggability=0),
           "equal": dict(genetics=.2, mr_pqtl=.2, scrna=.2, spatial=.2, druggability=.2)}
EXTRA = ["IL13", "OVOL1", "PPP6R1"]
rd = lambda f: pd.read_csv(RES / f, sep="\t")


def genetics():
    v2 = rd("candidate_genes_v2.tsv")
    lbf = rd("coloc_lbf.tsv")
    t3 = (lbf[(lbf["coloc_0.8"]) & lbf.gwas_robust & (lbf.tier == "tier3")]
          .groupby(["disease", "gene"])["PP.H4"].max().rename("max_PPH4_tier3_only").reset_index())
    g = v2[["disease", "gene", "max_PPH4", "best_context", "ubiquitous_eqtl", "tier1_specificity"]].merge(
        t3, on=["disease", "gene"], how="outer")
    g["genetics"] = np.where(g.max_PPH4.notna(), g.max_PPH4, 0.5 * g.max_PPH4_tier3_only.fillna(0))
    g.loc[g.ubiquitous_eqtl == True, "genetics"] *= 0.5
    g["genetic_basis"] = np.where(g.max_PPH4.notna(), "tier1/2 coloc", "tier3 only (x0.5)")
    # extras with weaker genetics (best PP.H4 >= 0.5 anywhere in robust loci)
    for gene in EXTRA:
        for dis in ["AD", "PSO"]:
            if ((g.gene == gene) & (g.disease == dis)).any(): continue
            x = lbf[(lbf.gene == gene) & (lbf.disease == dis) & lbf.gwas_robust]
            if len(x) and x["PP.H4"].max() >= 0.5:
                f = 0.5 if (x.loc[x["PP.H4"].idxmax(), "tier"] == "tier3") else 1
                g.loc[len(g)] = dict(disease=dis, gene=gene, genetics=f * x["PP.H4"].max(), genetic_basis="extra (PP.H4 >= 0.5)",
                                     best_context=x.loc[x["PP.H4"].idxmax(), "context"])
    return g


def mr_pqtl():
    mr = rd("cis_mr.tsv"); pc = rd("coloc_pqtl.tsv")
    pq = pc.groupby(["disease", "gene"]).agg(pqtl_coloc=("PP.H4", "max")).reset_index()
    h3 = pc.loc[pc.groupby(["disease", "gene"])["PP.H4"].idxmax(), ["disease", "gene", "PP.H3"]].rename(columns={"PP.H3": "pqtl_H3"})
    pq = pq.merge(h3, on=["disease", "gene"])
    rows = []
    for (dis, gene), d in mr.groupby(["disease", "gene"]):
        sig = d[d.FDR < 0.05]
        if sig.empty:
            s, why = 0.0, "not significant"
        else:
            robust = sig[(sig.n_snp >= 2) & (sig.p_ivw_random < 0.05) & (~sig.flag_imprecise)]
            s, why = (1.0, "significant, robust") if len(robust) else (0.5, "significant, single SNP / not robust")
            best = sig.loc[sig.p.idxmin()]
            why += f"; OR {best.OR_per_SD:.2f} ({best.source})"
        mr_dir = np.sign(d.loc[d.p.idxmin(), "OR_per_SD"] - 1) if not sig.empty else 0
        rows.append(dict(disease=dis, gene=gene, mr=s, mr_note=why, mr_direction=mr_dir))
    m = pd.DataFrame(rows).merge(pq, on=["disease", "gene"], how="outer")
    distinct = (m.pqtl_H3 > 0.5) & (m.pqtl_coloc < 0.5) & (m.mr > 0)
    m.loc[distinct, "mr"] = 0.25; m.loc[distinct, "mr_note"] += "; pQTL coloc: distinct variants (H3)"
    m["mr_pqtl"] = m[["mr", "pqtl_coloc"]].fillna(0).mean(1)
    m["mr_tested"] = m.mr.notna() | m.pqtl_coloc.notna()
    return m


def scrna():
    s = rd("scrna_expression_candidates.tsv")
    expr = s.Reynolds2021_expressed_in_skin.eq(True) | s.BroadAD_expressed_in_skin.eq(True)
    out = []
    for dis in ["AD", "PSO"]:
        up = (s.Reynolds2021_up_in_AD_lesional.eq(True) | s.BroadAD_up_in_AD_lesional.eq(True)) if dis == "AD" \
            else s.Reynolds2021_up_in_PSO_lesional.eq(True)
        out.append(pd.DataFrame(dict(disease=dis, gene=s.gene, scrna=0.5 * expr + 0.5 * up,
                                     scrna_top_celltype=s.Reynolds2021_top_cell_type)))
    return pd.concat(out)


def spatial():
    s = rd("spatial_candidates.tsv"); out = []
    loc = np.where(s.pct_spots_detected.fillna(0) < 1, 0,
                   np.where(s.top_zone_visium.astype(str).str.startswith(("epidermis", "immune")), 1, 0.5))
    for dis in ["AD", "PSO"]:
        fc = s[f"{dis}_spatial_mean_log2FC"]; up = s[f"{dis}_spatial_n_up_p05"]; dn = s[f"{dis}_spatial_n_down_p05"]
        ch = np.where((up >= 1) & (fc > 0), 1, np.where(fc > 0.3, 0.5, np.where(dn >= 1, 0.5, 0)))
        out.append(pd.DataFrame(dict(disease=dis, gene=s.gene, spatial=0.5 * ch + 0.5 * loc, spatial_zone=s.top_zone_visium,
                                     spatial_log2FC=fc, spatial_measured=s.pct_spots_detected.notna() | s.in_cosmx_panel.eq(True))))
    return pd.concat(out)


INHIB = {"INHIBITOR", "ANTAGONIST", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "INVERSE AGONIST", "DEGRADER",
         "BINDING AGENT", "DISRUPTING AGENT"}          # binding agents here are depleting antibodies / immunotoxins
ACTIV = {"AGONIST", "ACTIVATOR", "POSITIVE ALLOSTERIC MODULATOR", "PARTIAL AGONIST"}


def drug():
    """Gene-level druggability inputs; the direction check happens per disease in add_druggability()."""
    d = rd("druggability.tsv")
    return d[["gene", "max_clinical_stage", "direct_drug_actions", "tractability_structural", "category",
              "drugs_in_AD_or_PSO", "clinical_note", "gnomad_LOEUF", "LOEUF_lt_0.35"]]


def add_druggability(df):
    """1 = direct, non-withdrawn clinical drug whose action matches the needed direction; needed direction = inhibit
    by default (inflammatory disease) and when MR says more protein -> more risk;
    activate only when robust MR (score 1: >= 2 SNPs, stable) says more protein -> less risk. Otherwise: tractable (SM/AB) 0.7, else 0.3."""
    out, note = [], []
    for r in df.itertuples():
        need = ACTIV if (getattr(r, "mr", 0) or 0) >= 1 and r.mr_direction < 0 else INHIB  # only robust MR can flip to activation
        acts = set(str(r.direct_drug_actions).split(";")) if isinstance(r.direct_drug_actions, str) else set()
        tract = 0.7 if r.tractability_structural in ("SM", "AB", "SM+AB") else 0.3
        if (r.max_clinical_stage or 0) >= 1 and acts & need:
            out.append(1.0); note.append("clinical drug, direction matches" + (" (activation needed)" if need is ACTIV else ""))
        elif (r.max_clinical_stage or 0) >= 1:
            out.append(tract); note.append(f"clinical drug(s) {'/'.join(sorted(acts))} - opposite to needed "
                                           f"{'activation' if need is ACTIV else 'inhibition'}; scored by tractability")
        else:
            out.append(tract); note.append("no direct clinical drug; tractability " + str(r.tractability_structural))
    df["druggability"] = out; df["druggability_note"] = note
    return df


def score(df, w):
    return sum(df[k].fillna(0) * v for k, v in w.items())


def main():
    df = (genetics().merge(mr_pqtl(), on=["disease", "gene"], how="left")
          .merge(scrna(), on=["disease", "gene"], how="left").merge(spatial(), on=["disease", "gene"], how="left")
          .merge(drug(), on="gene", how="left"))
    df["mr_direction"] = df.mr_direction.fillna(0); df = add_druggability(df)
    for k in COMP: df[k] = df[k].fillna(0).clip(0, 1)
    for name, w in WEIGHTS.items():
        df[f"score_{name}"] = score(df, w)
        df[f"rank_{name}"] = df.groupby("disease")[f"score_{name}"].rank(ascending=False, method="min").astype(int)
    df["score"] = df.score_default
    df["safety_flag_LOEUF<0.35"] = df["LOEUF_lt_0.35"].fillna(False)
    df["not_measured"] = [", ".join(k for k, ok in [("mr/pQTL", t), ("spatial", s)] if not ok)
                          for t, s in zip(df.mr_tested.fillna(False), df.spatial_measured.fillna(False))]
    cols = ["gene", "score"] + COMP + ["rank_default", "rank_genetics_only", "rank_no_druggability", "rank_equal",
            "genetic_basis", "best_context", "mr_note", "pqtl_coloc", "scrna_top_celltype", "spatial_zone", "spatial_log2FC",
            "category", "druggability_note", "clinical_note", "drugs_in_AD_or_PSO", "gnomad_LOEUF", "safety_flag_LOEUF<0.35", "not_measured"]
    sens = []
    for dis in ["AD", "PSO"]:
        d = df[df.disease == dis].sort_values("score", ascending=False)
        d[cols].to_csv(RES / f"priority_{dis}.tsv", sep="\t", index=False)
        top = set(d.head(10).gene)
        for name in WEIGHTS:
            t = set(d.nsmallest(10, f"rank_{name}").gene)
            sens.append(dict(disease=dis, weights=name, top10_overlap_with_default=len(top & t),
                             entered=", ".join(sorted(t - top)), left=", ".join(sorted(top - t))))
    pd.DataFrame(sens).to_csv(RES / "priority_sensitivity.tsv", sep="\t", index=False)
    a = df[df.disease == "AD"].set_index("gene"); p = df[df.disease == "PSO"].set_index("gene")
    sh = a.index.intersection(p.index)
    shared = pd.DataFrame({"score_AD": a.loc[sh, "score"], "rank_AD": a.loc[sh, "rank_default"],
                           "score_PSO": p.loc[sh, "score"], "rank_PSO": p.loc[sh, "rank_default"],
                           "genetics_AD": a.loc[sh, "genetics"], "genetics_PSO": p.loc[sh, "genetics"],
                           "druggability": a.loc[sh, "druggability"], "category": a.loc[sh, "category"]})
    shared["mean_score"] = shared[["score_AD", "score_PSO"]].mean(1)
    shared.sort_values("mean_score", ascending=False).reset_index().to_csv(RES / "shared_targets.tsv", sep="\t", index=False)
    # heatmap top-20 per disease
    fig, ax = plt.subplots(1, 2, figsize=(11, 8))
    for i, dis in enumerate(["AD", "PSO"]):
        d = df[df.disease == dis].nlargest(20, "score").set_index("gene")
        m = d[COMP + ["score"]]
        ax[i].imshow(m.values, cmap="viridis", vmin=0, vmax=1, aspect="auto")
        ax[i].set_xticks(range(m.shape[1]), m.columns, rotation=45, ha="right", fontsize=8)
        ax[i].set_yticks(range(len(m)), [f"{g}{' *' if d.loc[g, 'safety_flag_LOEUF<0.35'] == True else ''}" for g in m.index], fontsize=8)
        for (y, x), v in np.ndenumerate(m.values):
            ax[i].text(x, y, f"{v:.2f}", ha="center", va="center", fontsize=6, color="w" if v < 0.6 else "k")
        ax[i].set_title(f"{'Atopic dermatitis' if dis == 'AD' else 'Psoriasis'}: top 20", fontsize=10)
    fig.text(0.01, 0.01, "* LOEUF < 0.35 (loss-of-function intolerant; safety flag). Components in [0,1]; "
             "score = 0.30 genetics + 0.20 MR/pQTL + 0.15 scRNA + 0.15 spatial + 0.20 druggability", fontsize=7)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(FIG / "priority_heatmap.png", dpi=130); plt.close(fig)
    pd.set_option("display.width", 250)
    for dis in ["AD", "PSO"]:
        print(f"== {dis}")
        print(df[df.disease == dis].nlargest(15, "score")[["gene", "score"] + COMP + ["rank_genetics_only", "rank_no_druggability",
              "rank_equal", "safety_flag_LOEUF<0.35"]].round(2).to_string(index=False))
    print(pd.DataFrame(sens).to_string(index=False))
    print(shared.sort_values("mean_score", ascending=False).round(2).to_string())


if __name__ == "__main__":
    main()

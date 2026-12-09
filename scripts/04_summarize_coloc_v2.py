"""coloc v2, step d: collect coloc.bf_bf results, add tiers, candidate genes, compare with CLPP.

Tiers (context relevance for AD/PSO):
  tier1  skin; immune cell types (T, B, NK, monocytes, DC, Treg, MAIT, gdT ...)
  tier2  whole blood, LCL, spleen
  tier3  everything else
coloc.bf_bf was run only on the priority datasets (GTEx v10 skin x2, whole blood, OneK1K_reannotated),
so tier3 evidence comes from the CS-level CLPP run (02_coloc_clpp.py) over all eQTL Catalogue/GTEx
tissues and is reported in separate columns/sheet; it does not enter the ranking.

"Ubiquitous eQTL" flag: the gene colocalises (CLPP >= 0.1) with the same GWAS CS in >= 50% of the
GTEx v10 tissues in which it has any eQTL credible set (and in >= 5 tissues).

Outputs: results/coloc_lbf.tsv, results/candidate_genes_v2.tsv, results/clpp_vs_lbf.tsv,
         results/coloc_v2_report.xlsx (sheets: candidates_AD, candidates_PSO, tier3_other_tissues,
         all_pairs_lbf, clpp_vs_lbf, method)
"""
import json, re
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import polars as pl

QTL = DATA_DIR / "genetics/qtl"
ROOT = Path(__file__).resolve().parents[1]
RES, WORK = ROOT / "results", ROOT / "work"
H4, H4_SENS = 0.8, 0.5

IMMUNE_CELL = re.compile(r"\b(T cell|B cell|monocyte|NK|natural killer|dendritic|DC|MAIT|macrophage|mast cell|"
                         r"plasma cell|plasmablast|innate lymphoid|gdT|gamma-delta|Treg|regulatory|CTL|TCM|TEM|"
                         r"Tem/Temra|neutrophil|thymus-derived|lymphocyte|leukocyte)\b|\bCD(4|8|16|56)\b|"
                         r"alpha-beta|T cells?\b|Treg memory")


def tier(label):
    l = label.lower()
    if "skin" in l:
        return "tier1"
    if "fibroblast" in l:
        return "tier3"
    if IMMUNE_CELL.search(label):
        return "tier1"
    if re.search(r"\b(blood|spleen|LCL)\b", label, re.I):
        return "tier2"
    return "tier3"


def context_label(ctx):
    src, rest = ctx.split(":", 1)
    parts = rest.split("|")
    return parts[1] if src == "eQTLCat" else parts[0].replace("_", " ")


def main():
    meta = pl.read_csv(QTL / "dataset_metadata.tsv", separator="\t", infer_schema_length=0)
    names = json.loads((WORK / "gene_names.json").read_text())
    win = pl.read_parquet(WORK / "cs_gene_window.parquet")
    names.update({g: n for g, n in win.select("gene_id", "gene").unique().iter_rows() if g not in names})
    loci = pl.concat([pl.read_csv(RES / f, separator="\t", infer_schema_length=0)
                      for f in ["ad_loci.tsv", "pso_loci.tsv"]]).select(
        "disease", "cs_uid", "lead_rsid", "lead_p", "nearest_gene",
        (pl.col("genome_wide_sig") == "true").alias("gwas_gws"),
        (pl.col("low_purity") == "true").alias("gwas_low_purity"))

    files = sorted((WORK / "coloc_lbf").glob("*.tsv"))
    lbf = pl.concat([pl.read_csv(f, separator="\t", infer_schema_length=0) for f in files if f.stat().st_size > 0],
                    how="diagonal_relaxed")
    for c in ["PP.H3", "PP.H4", "PP.H3_p12_1e5", "PP.H4_p12_1e5"]:
        lbf = lbf.with_columns(pl.col(c).cast(pl.Float64, strict=False))
    lbf = lbf.join(meta.select("dataset_id", "study_label", "tissue_label"), on="dataset_id", how="left")
    lbf = lbf.with_columns(
        (pl.col("study_label") + "|" + pl.col("tissue_label")).alias("context"),
        pl.col("tissue_label").map_elements(tier, return_dtype=pl.Utf8).alias("tier"),
        pl.col("gene_id").replace_strict(names, default=pl.col("gene_id")).alias("gene"))
    lbf = lbf.join(loci, on=["disease", "cs_uid"], how="left")
    lbf = lbf.with_columns((pl.col("gwas_gws") & ~pl.col("gwas_low_purity")).alias("gwas_robust"),
                           (pl.col("PP.H4") >= H4).fill_null(False).alias("coloc_0.8"),
                           (pl.col("PP.H4") >= H4_SENS).fill_null(False).alias("coloc_0.5"),
                           (pl.col("PP.H4_p12_1e5") >= H4).fill_null(False).alias("coloc_0.8_p12_1e5"))
    lbf = lbf.sort(["disease", "PP.H4"], descending=[False, True], nulls_last=True)
    lbf_out = lbf.select("disease", "cs_uid", "lead_rsid", "lead_p", "gwas_robust", "nearest_gene",
                         "gene", "gene_id", "signal", "tier", "context", "dataset_id", "nsnps",
                         pl.col("PP.H3").round(4), pl.col("PP.H4").round(4),
                         pl.col("PP.H4_p12_1e5").round(4), "hit_snp",
                         "coloc_0.8", "coloc_0.5", "coloc_0.8_p12_1e5")
    lbf_out.write_csv(RES / "coloc_lbf.tsv", separator="\t")

    # ---- tier3 + ubiquity from the CLPP run over all tissues
    clpp = pl.read_csv(RES / "coloc_clpp.tsv", separator="\t", infer_schema_length=0).with_columns(
        pl.col("clpp").cast(pl.Float64))
    clpp = clpp.with_columns(
        pl.col("qtl_context").map_elements(lambda c: tier(context_label(c)), return_dtype=pl.Utf8).alias("tier"),
        pl.col("qtl_context").map_elements(context_label, return_dtype=pl.Utf8).alias("tissue"))
    clpp_col = clpp.filter(pl.col("clpp") >= 0.1)
    tier3 = (clpp_col.filter(pl.col("tier") == "tier3")
                     .select("disease", "cs_uid", "lead_rsid", "gene", "gene_id", "qtl_context",
                             "clpp", "gwas_gws", "gwas_low_purity")
                     .sort(["disease", "gene", "clpp"], descending=[False, False, True]))
    tier3.write_csv(RES / "tier3_other_tissues_clpp.tsv", separator="\t")

    gtex_ids = meta.filter((pl.col("study_label") == "GTEx_v10") & (pl.col("quant_method") == "ge"))["dataset_id"]
    genes = lbf["gene_id"].unique().to_list()
    gtex_cs = (pl.scan_parquet(QTL / "eQTL_Catalogue_r8-beta_cs_ge_190926.parquet")
                 .filter(pl.col("dataset_id").is_in(gtex_ids.to_list()) & pl.col("gene_id").is_in(genes))
                 .group_by("gene_id").agg(pl.col("dataset_id").n_unique().alias("n_gtex_with_eqtl"))
                 .collect())
    gtex_col = (clpp_col.filter(pl.col("qtl_context").str.starts_with("eQTLCat:GTEx_v10|"))
                        .group_by("disease", "cs_uid", "gene_id")
                        .agg(pl.col("qtl_context").n_unique().alias("n_gtex_coloc_clpp")))
    t3 = (clpp_col.filter(pl.col("tier") == "tier3").group_by("disease", "gene_id")
                  .agg(pl.col("qtl_context").n_unique().alias("n_tier3"),
                       pl.col("tissue").unique().sort().str.join("; ").alias("tier3_contexts_clpp")))

    # ---- candidate genes (robust GWAS CS, PP.H4 >= 0.8)
    # tier3 coloc.bf_bf hits (e.g. GTEx testis) are reported like CLPP tier3 evidence, never ranked
    lbf_t3 = (lbf.filter(pl.col("gwas_robust") & pl.col("coloc_0.8") & (pl.col("tier") == "tier3"))
                 .group_by("disease", "gene_id")
                 .agg(pl.col("context").unique().sort().str.join("; ").alias("tier3_contexts_lbf"),
                      pl.col("context").n_unique().alias("n_tier3_lbf"),
                      pl.col("PP.H4").max().round(4).alias("max_PPH4_tier3")))
    hits = lbf.filter(pl.col("gwas_robust") & pl.col("coloc_0.8") & (pl.col("tier") != "tier3"))
    ubi = (hits.select("disease", "cs_uid", "gene_id").unique()
               .join(gtex_col, on=["disease", "cs_uid", "gene_id"], how="left")
               .join(gtex_cs, on="gene_id", how="left")
               .with_columns(pl.col("n_gtex_coloc_clpp").fill_null(0), pl.col("n_gtex_with_eqtl").fill_null(0))
               .with_columns(((pl.col("n_gtex_coloc_clpp") >= 5) &
                              (pl.col("n_gtex_coloc_clpp") >= 0.5 * pl.col("n_gtex_with_eqtl"))).alias("ubi"))
               .group_by("disease", "gene_id")
               .agg(pl.col("ubi").any().alias("ubiquitous_eqtl"),
                    pl.col("n_gtex_coloc_clpp").max().alias("n_gtex_coloc_clpp"),
                    pl.col("n_gtex_with_eqtl").max().alias("n_gtex_with_eqtl")))
    best = (hits.sort("PP.H4", descending=True).group_by("disease", "gene_id", maintain_order=True)
                .agg(pl.col("context").first().alias("best_context")))
    sens = (lbf.filter(pl.col("gwas_robust")).group_by("disease", "gene_id")
               .agg(pl.col("coloc_0.5").sum().alias("n_coloc_PPH4_0.5"),
                    pl.col("PP.H4_p12_1e5").max().round(4).alias("max_PPH4_p12_1e5")))
    cand = (hits.group_by("disease", "gene", "gene_id")
                .agg(pl.col("PP.H4").max().round(4).alias("max_PPH4"),
                     (pl.col("tier") == "tier1").sum().alias("n_tier1"),
                     (pl.col("tier") == "tier2").sum().alias("n_tier2"),
                     pl.col("cs_uid").n_unique().alias("n_loci"),
                     pl.col("lead_rsid").unique().sort().str.join(",").alias("gwas_leads"),
                     pl.col("context").unique().sort().str.join("; ").alias("contexts_PPH4_0.8"))
                .join(best, on=["disease", "gene_id"], how="left")
                .join(t3, on=["disease", "gene_id"], how="left")
                .join(sens, on=["disease", "gene_id"], how="left")
                .join(ubi, on=["disease", "gene_id"], how="left")
                .join(lbf_t3, on=["disease", "gene_id"], how="left")
                .with_columns(pl.col("n_tier3").fill_null(0) + pl.col("n_tier3_lbf").fill_null(0))
                .with_columns((pl.col("n_tier1") / (pl.col("n_tier1") + pl.col("n_tier2") + pl.col("n_tier3")))
                              .round(3).alias("tier1_specificity")))
    ad_g = set(cand.filter(pl.col("disease") == "AD")["gene_id"].to_list())
    pso_g = set(cand.filter(pl.col("disease") == "PSO")["gene_id"].to_list())
    cand = cand.with_columns(
        pl.when(pl.col("disease") == "AD").then(pl.col("gene_id").is_in(list(pso_g)))
          .otherwise(pl.col("gene_id").is_in(list(ad_g))).alias("in_other_disease"))
    cand = cand.select("disease", "gene", "gene_id", "max_PPH4", "best_context", "n_tier1", "n_tier2",
                       "n_tier3", "tier1_specificity", "ubiquitous_eqtl", "n_gtex_coloc_clpp",
                       "n_gtex_with_eqtl", "n_loci", "gwas_leads", "in_other_disease",
                       "n_coloc_PPH4_0.5", "max_PPH4_p12_1e5", "contexts_PPH4_0.8",
                       "tier3_contexts_clpp", "tier3_contexts_lbf", "max_PPH4_tier3").sort(
        ["disease", "max_PPH4", "n_tier1"], descending=[False, True, True])
    cand.write_csv(RES / "candidate_genes_v2.tsv", separator="\t")

    # ---- comparison with CLPP candidates
    old = pl.concat([pl.read_csv(RES / "candidate_genes.tsv", separator="\t", infer_schema_length=0)
                       .select("gene", "gene_id", "max_clpp").with_columns(pl.lit("AD").alias("disease")),
                     pl.read_csv(RES / "candidate_genes_pso.tsv", separator="\t", infer_schema_length=0)
                       .select("gene", "gene_id", "max_clpp").with_columns(pl.lit("PSO").alias("disease"))])
    tested = lbf.filter(pl.col("gwas_robust")).group_by("disease", "gene_id").agg(
        pl.col("PP.H4").max().round(4).alias("max_PPH4_any"))
    cmp = (old.join(cand.select("disease", "gene_id", "max_PPH4"), on=["disease", "gene_id"], how="full",
                    coalesce=True)
              .join(tested, on=["disease", "gene_id"], how="left")
              .with_columns(pl.coalesce("gene", pl.col("gene_id").replace_strict(names, default=pl.col("gene_id")))
                              .alias("gene"))
              .with_columns(pl.when(pl.col("max_clpp").is_not_null() & pl.col("max_PPH4").is_not_null()).then(pl.lit("both"))
                              .when(pl.col("max_PPH4").is_not_null()).then(pl.lit("new_in_lbf"))
                              .when(pl.col("max_PPH4_any").is_null()).then(pl.lit("clpp_only_not_tested_in_lbf"))
                              .otherwise(pl.lit("clpp_only_lbf_below_0.8")).alias("status"))
              .select("disease", "gene", "gene_id", "status", "max_clpp", "max_PPH4", "max_PPH4_any")
              .sort(["disease", "status", "gene"]))
    cmp.write_csv(RES / "clpp_vs_lbf.tsv", separator="\t")

    method = pl.DataFrame({"item": [
        "GWAS", "eQTL (coloc.bf_bf)", "Method", "Priors", "Thresholds", "Tiers", "tier3", "Ubiquitous flag",
        "Limitations"], "description": [
        "FinnGen R13 SuSiE L12_ATOPIC / L12_PSORIASIS; robust CS = lead p<5e-8 and not low purity",
        "eQTL Catalogue r8 SuSiE lbf: GTEx v10 skin (2), whole blood; OneK1K_reannotated 15 immune cell types",
        "coloc.bf_bf (coloc 5.2.3) on SuSiE log Bayes factors of one GWAS CS x one eQTL CS; genes within +-500 kb of the GWAS lead; no LD matrix",
        "p1=p2=1e-4, p12=5e-6 (sensitivity 1e-5)",
        "colocalisation PP.H4>=0.8 (sensitivity 0.5)",
        "tier1 skin + immune cell types; tier2 whole blood, LCL, spleen; tier3 other tissues",
        "tier3 only from CS-level CLPP>=0.1 over all eQTL Catalogue/GTEx tissues (no lbf downloaded); shown, not ranked",
        ">=50% of GTEx v10 tissues with an eQTL CS for the gene colocalise (CLPP>=0.1) with the same GWAS CS, and >=5 tissues",
        "Finnish GWAS vs mostly European eQTL; no keratinocyte/skin cell-type eQTL; bf_bf assumes SuSiE signals are correctly separated on both sides; variants missing on one side are dropped (overlap.min=0.5)"]})
    import xlsxwriter  # noqa: F401  (needed by write_excel)
    with xlsxwriter.Workbook(RES / "coloc_v2_report.xlsx") as wb:
        sheets = [("candidates_AD", cand.filter(pl.col("disease") == "AD")),
                         ("candidates_PSO", cand.filter(pl.col("disease") == "PSO")),
                         ("tier3_other_tissues", tier3), ("clpp_vs_lbf", cmp),
                         ("all_pairs_lbf", lbf_out.filter(pl.col("PP.H4") >= 0.1)), ("method", method)]
        # skin scRNA expression of candidates (05_scrna_expression.py), if already computed
        for name, f in [("scrna_expression", "scrna_expression_candidates.tsv"),
                        ("scrna_by_celltype", "scrna_expression_by_celltype.tsv"),
                        ("scrna_lesional_pb", "scrna_pseudobulk_lesional.tsv"),
                        # cis-MR (06_cis_mr.py) and druggability (07_druggability.py)
                        ("cis_mr", "cis_mr.tsv"), ("cis_mr_instruments", "cis_mr_instruments.tsv"),
                        ("druggability", "druggability.tsv"), ("coloc_pqtl", "coloc_pqtl.tsv"),
                        ("spatial", "spatial_candidates.tsv"), ("priority_AD", "priority_AD.tsv"),
                        ("priority_PSO", "priority_PSO.tsv"), ("shared_targets", "shared_targets.tsv"),
                        ("priority_sensitivity", "priority_sensitivity.tsv"),
                        ("deconv_gene_celltype", "deconv_gene_celltype.tsv"), ("deconv_L_vs_NL", "deconv_celltype_L_vs_NL.tsv"),
                        ("druggability_drugs", "druggability_drugs.tsv"),
                        ("deconv_rctd", "deconv_rctd_gene_celltype.tsv"), ("deconv_rctd_L_vs_NL", "deconv_rctd_celltype_L_vs_NL.tsv"),
                        ("deconv_rctd_vs_nnls", "deconv_rctd_vs_nnls.tsv")]:
            if (RES / f).exists():
                sheets.append((name, pl.read_csv(RES / f, separator="\t", infer_schema_length=10000)))
        for name, df in sheets:
            df.write_excel(wb, worksheet=name, autofit=True)

    for d in ["AD", "PSO"]:
        s = lbf.filter(pl.col("disease") == d)
        r = s.filter(pl.col("gwas_robust"))
        print(d, "pairs:", s.height, "| robust-CS pairs:", r.height,
              "PP.H4>=0.8:", r["coloc_0.8"].sum(), ">=0.5:", r["coloc_0.5"].sum(),
              "p12=1e-5 >=0.8:", r["coloc_0.8_p12_1e5"].sum(),
              "| loci with coloc:", r.filter(pl.col("coloc_0.8"))["cs_uid"].n_unique(),
              "| genes:", cand.filter(pl.col("disease") == d).height)
    print("shared genes:", len(ad_g & pso_g))
    print(cmp.group_by("disease", "status").len().sort("disease", "status"))


if __name__ == "__main__":
    main()

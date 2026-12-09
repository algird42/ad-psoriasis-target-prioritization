"""coloc v2, step a: GWAS-side SuSiE log Bayes factors per credible set.

FinnGen SuSiE `cs` index equals the SuSiE component L (checked: alpha{cs} == cs_specific_prob),
so the lbf vector of a CS is lbf_variable{cs} over all variants of its fine-mapping region.

Output: work/gwas_lbf.parquet / .tsv  (disease, cs_uid, chrom, pos, ref, alt | key, lbf)
        work/cs_gene_window.parquet  (disease, cs_uid, gene_id, gene) genes within +-500 kb of lead
"""
import json
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import polars as pl

FG = DATA_DIR / "genetics/finngen"
ROOT = Path(__file__).resolve().parents[1]
RES, WORK = ROOT / "results", ROOT / "work"
TRAITS = {"AD": "L12_ATOPIC", "PSO": "L12_PSORIASIS"}
WINDOW = 500_000


def main():
    out = []
    for dis, trait in TRAITS.items():
        loci = pl.read_csv(RES / ("ad_loci.tsv" if dis == "AD" else "pso_loci.tsv"), separator="\t")
        need = loci.select("region", "cs").unique()
        lbf_cols = [f"lbf_variable{i}" for i in range(1, 11)]
        snp = pl.read_csv(FG / f"finngen_R13_{trait}.SUSIE.snp.bgz", separator="\t",
                          columns=["region", "v"] + lbf_cols, null_values=["NA"],
                          infer_schema_length=0)
        snp = snp.filter(pl.col("region").is_in(need["region"].unique().to_list()))
        for region, cs in need.iter_rows():
            sub = snp.filter(pl.col("region") == region).select(
                "v", pl.col(f"lbf_variable{cs}").cast(pl.Float64).alias("lbf"))
            p = sub["v"].str.split(":")
            out.append(sub.with_columns(
                pl.lit(dis).alias("disease"), pl.lit(f"{region}_cs{cs}").alias("cs_uid"),
                p.list.get(0).str.replace("^23$", "X").alias("chrom"),
                p.list.get(1).cast(pl.Int64).alias("pos"),
                p.list.get(2).alias("ref"), p.list.get(3).alias("alt")).drop("v"))
        del snp
    g = pl.concat(out).unique(subset=["disease", "cs_uid", "chrom", "pos", "ref", "alt"])
    g.write_parquet(WORK / "gwas_lbf.parquet")
    # allele-order-free key shared with 03b, TSV for the R step
    g.with_columns(pl.concat_str([pl.col("chrom"), pl.col("pos").cast(pl.Utf8),
                                  pl.min_horizontal("ref", "alt"), pl.max_horizontal("ref", "alt")],
                                 separator=":").alias("key")
                   ).select("disease", "cs_uid", "key", "lbf").write_csv(WORK / "gwas_lbf.tsv", separator="\t")
    print("GWAS CS:", g["cs_uid"].n_unique(), "rows:", g.height)

    # genes (all biotypes) within +-500 kb of each lead, from the Ensembl cache written by 01_loci.py
    cache = json.loads((WORK / "ensembl_genes_cache.json").read_text())
    rows = []
    for f, dis in [("ad_loci.tsv", "AD"), ("pso_loci.tsv", "PSO")]:
        for r in pl.read_csv(RES / f, separator="\t", infer_schema_length=0).iter_rows(named=True):
            pos = int(r["lead_pos"])
            key = f"{r['chrom']}:{max(1, pos - WINDOW)}-{pos + WINDOW}"
            for gene in cache[key]:
                rows.append({"disease": dis, "cs_uid": r["cs_uid"], "gene_id": gene["id"],
                             "gene": gene["name"], "biotype": gene["biotype"]})
    w = pl.DataFrame(rows).unique()
    w.write_parquet(WORK / "cs_gene_window.parquet")
    w.write_csv(WORK / "cs_gene_window.tsv", separator="\t")
    print("CS-gene pairs in window:", len(rows))


if __name__ == "__main__":
    main()

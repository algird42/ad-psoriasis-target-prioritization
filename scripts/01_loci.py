"""Step 1: AD and psoriasis loci from FinnGen R13 SuSiE credible sets.

Reads finngen_R13_L12_{ATOPIC,PSORIASIS}.SUSIE.{cred,snp}.bgz from the flash drive,
keeps variants inside 95% credible sets, defines the lead variant (max CS-specific PIP),
annotates protein-coding genes within +-500 kb of the lead (Ensembl REST, GRCh38).

Outputs:
  results/ad_loci.tsv, results/pso_loci.tsv   one row per credible set
  work/cs_variants.parquet                    CS variants (both traits) for coloc
"""
import json, time, urllib.request
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import polars as pl

FG = DATA_DIR / "genetics/finngen"
ROOT = Path(__file__).resolve().parents[1]
RES, WORK = ROOT / "results", ROOT / "work"
WINDOW = 500_000
GWS = 5e-8
TRAITS = {"AD": "L12_ATOPIC", "PSO": "L12_PSORIASIS"}
GENE_CACHE = WORK / "ensembl_genes_cache.json"


def read_snp(trait):
    cols = ["trait", "region", "v", "rsid", "chromosome", "position", "allele1", "allele2",
            "maf", "beta", "se", "p", "prob", "cs", "cs_specific_prob", "low_purity"]
    df = pl.read_csv(FG / f"finngen_R13_{trait}.SUSIE.snp.bgz", separator="\t",
                     columns=cols, null_values=["NA"], infer_schema_length=0)
    df = df.filter(pl.col("cs").cast(pl.Int32) > 0)
    return df.with_columns(
        pl.col("position").cast(pl.Int64), pl.col("cs").cast(pl.Int32),
        *[pl.col(c).cast(pl.Float64) for c in ["maf", "beta", "se", "p", "prob", "cs_specific_prob"]],
        pl.col("chromosome").str.replace("chr", "").str.replace("^23$", "X").alias("chrom"),
    )


def ensembl_genes(chrom, start, end, cache):
    key = f"{chrom}:{max(1, start)}-{end}"
    if key in cache:
        return cache[key]
    url = (f"https://rest.ensembl.org/overlap/region/human/{key}"
           "?feature=gene;content-type=application/json")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                data = json.load(r)
            break
        except Exception:
            time.sleep(2 * (attempt + 1))
    else:
        raise RuntimeError(f"Ensembl REST failed for {key}")
    genes = [{"id": g["gene_id"], "name": g.get("external_name") or g["gene_id"],
              "biotype": g["biotype"], "start": g["start"], "end": g["end"]} for g in data]
    cache[key] = genes
    time.sleep(0.1)
    return genes


def main():
    WORK.mkdir(exist_ok=True); RES.mkdir(exist_ok=True)
    cache = json.loads(GENE_CACHE.read_text()) if GENE_CACHE.exists() else {}
    all_vars = []
    for label, trait in TRAITS.items():
        snp = read_snp(trait).with_columns(pl.lit(label).alias("disease"))
        snp = snp.with_columns((pl.col("region") + "_cs" + pl.col("cs").cast(pl.Utf8)).alias("cs_uid"))
        all_vars.append(snp)
        cred = pl.read_csv(FG / f"finngen_R13_{trait}.SUSIE.cred.bgz", separator="\t",
                           null_values=["NA"])
        lead = (snp.sort("cs_specific_prob", descending=True)
                   .group_by("cs_uid", maintain_order=True).first())
        minp = snp.group_by("cs_uid").agg(pl.col("p").min().alias("min_p_in_cs"),
                                          pl.len().alias("n_variants"))
        loci = (lead.join(minp, on="cs_uid")
                    .join(cred.select("region", "cs", "cs_log10bf", "cs_min_r2", "cs_size",
                                      pl.col("low_purity").cast(pl.Utf8).alias("cs_low_purity")),
                          on=["region", "cs"], how="left"))
        rows = []
        for r in loci.iter_rows(named=True):
            genes = ensembl_genes(r["chrom"], r["position"] - WINDOW, r["position"] + WINDOW, cache)
            pc = [g for g in genes if g["biotype"] == "protein_coding"]
            def dist(g):
                return 0 if g["start"] <= r["position"] <= g["end"] else min(
                    abs(g["start"] - r["position"]), abs(g["end"] - r["position"]))
            pc.sort(key=dist)
            rows.append({
                "disease": label, "cs_uid": r["cs_uid"], "region": r["region"], "cs": r["cs"],
                "lead_variant": r["v"], "lead_rsid": r["rsid"], "chrom": r["chrom"],
                "lead_pos": r["position"], "lead_p": r["p"], "lead_beta": r["beta"],
                "lead_cs_pip": round(r["cs_specific_prob"], 4), "min_p_in_cs": r["min_p_in_cs"],
                "cs_size": r["n_variants"], "cs_log10bf": r["cs_log10bf"], "cs_min_r2": r["cs_min_r2"],
                "low_purity": r["cs_low_purity"],
                "genome_wide_sig": r["p"] < GWS,
                "nearest_gene": pc[0]["name"] if pc else "",
                "genes_500kb": ",".join(g["name"] for g in pc),
                "n_genes_500kb": len(pc),
            })
        GENE_CACHE.write_text(json.dumps(cache))
        out = pl.DataFrame(rows).sort(["chrom", "lead_pos"])
        name = "ad_loci.tsv" if label == "AD" else "pso_loci.tsv"
        out.write_csv(RES / name, separator="\t")
        print(label, "CS:", out.height, "genome-wide (lead p<5e-8):", out["genome_wide_sig"].sum())
    pl.concat(all_vars).select(
        "disease", "cs_uid", "region", "cs", "v", "rsid", "chrom", "position",
        "allele1", "allele2", "p", "prob", "cs_specific_prob"
    ).write_parquet(WORK / "cs_variants.parquet")


if __name__ == "__main__":
    main()

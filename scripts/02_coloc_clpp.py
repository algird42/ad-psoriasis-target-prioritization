"""Step 2: credible-set level colocalisation (CLPP) of FinnGen AD/PSO CS with eQTL CS.

CLPP(gwas CS, eQTL CS) = sum over shared variants of PIP_gwas (CS-specific alpha) * PIP_eqtl.
Variants matched on chrom:pos:ref:alt (hg38), allowing ref/alt swap.

eQTL sources:
  * GTEx v10 SuSiE (Skin_Sun_Exposed_Lower_leg, Skin_Not_Sun_Exposed_Suprapubic, Whole_Blood)
  * eQTL Catalogue r8-beta credible sets, quant_method = ge, all datasets (categorised as
    skin / immune / other from dataset_metadata.tsv)

Outputs: results/coloc_clpp.tsv, results/candidate_genes.tsv
"""
import json, re, tarfile, urllib.request
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import polars as pl

QTL = DATA_DIR / "genetics/qtl"
ROOT = Path(__file__).resolve().parents[1]
RES, WORK = ROOT / "results", ROOT / "work"
GTEX_TISSUES = ["Skin_Sun_Exposed_Lower_leg", "Skin_Not_Sun_Exposed_Suprapubic", "Whole_Blood"]
COLOC, STRONG = 0.1, 0.5
# matched against the tissue/cell label only, case-sensitive, whole words
IMMUNE_RE = re.compile(r"\b(T cell|B cell|monocyte|NK|natural killer|dendritic|MAIT|macrophage|mast cell|"
                       r"plasma cell|plasmablast|innate lymphoid|gdT|gamma-delta|Treg|regulatory|CTL|"
                       r"TCM|TEM|Tem/Temra|neutrophil|blood|LCL|spleen|thymus-derived|platelet|"
                       r"megakaryocyte|PBMC|lymphocyte|granulocyte|leukocyte)\b|"
                       r"\bCD(4|8|16|56)\b|alpha-beta|T cells?\b")


def gwas_variants():
    g = pl.read_parquet(WORK / "cs_variants.parquet").unique(subset=["disease", "cs_uid", "v"])
    parts = g["v"].str.split(":")
    g = g.with_columns(
        parts.list.get(0).str.replace("^23$", "X").alias("chrom"),
        parts.list.get(1).cast(pl.Int64).alias("pos"),
        parts.list.get(2).alias("ref"), parts.list.get(3).alias("alt"))
    loci = pl.concat([pl.read_csv(RES / f, separator="\t", infer_schema_length=0)
                      for f in ["ad_loci.tsv", "pso_loci.tsv"]])
    loci = loci.select("disease", "cs_uid", "lead_variant", "lead_rsid", "lead_p", "nearest_gene",
                       pl.col("genome_wide_sig").alias("gwas_gws"),
                       pl.col("low_purity").alias("gwas_low_purity"))
    return g, loci


def match(g, q):
    """Join GWAS CS variants with eQTL rows (q has chrom,pos,ref,alt,pip,...), allele-swap aware."""
    k = ["chrom", "pos"]
    j = g.join(q, on=k, suffix="_q")
    j = j.filter(((pl.col("ref") == pl.col("ref_q")) & (pl.col("alt") == pl.col("alt_q"))) |
                 ((pl.col("ref") == pl.col("alt_q")) & (pl.col("alt") == pl.col("ref_q"))))
    return j


def eqtl_catalogue(g):
    meta = pl.read_csv(QTL / "dataset_metadata.tsv", separator="\t", infer_schema_length=0)
    meta = meta.filter(pl.col("quant_method") == "ge")
    keys = g.select("chrom", "pos").unique()
    q = (pl.scan_parquet(QTL / "eQTL_Catalogue_r8-beta_cs_ge_190926.parquet")
           .select("dataset_id", "molecular_trait_id", "gene_id", "chromosome", "position",
                   "ref", "alt", "cs_id", "cs_size", "pip")
           .with_columns(pl.col("chromosome").alias("chrom"), pl.col("position").cast(pl.Int64).alias("pos"))
           .join(keys.lazy(), on=["chrom", "pos"], how="semi")
           .unique(subset=["dataset_id", "cs_id", "chrom", "pos", "ref", "alt"])
           .collect())
    j = match(g, q)
    j = j.join(meta.select("dataset_id", "study_label", "tissue_label", "condition_label"),
               on="dataset_id", how="left")
    j = j.with_columns(
        (pl.lit("eQTLCat:") + pl.col("study_label") + "|" + pl.col("tissue_label") +
         pl.when(pl.col("condition_label") != "naive").then("|" + pl.col("condition_label"))
           .otherwise(pl.lit(""))).alias("qtl_context"),
        # one CS per dataset: several datasets can share a study|tissue label
        (pl.col("dataset_id") + ":" + pl.col("cs_id")).alias("qtl_cs"))
    return j


def gtex(g):
    out = []
    with tarfile.open(QTL / "GTEx_v10_SuSiE_eQTL.tar") as tf:
        for t in GTEX_TISSUES:
            member = tf.getmember(f"{t}.v10.eQTLs.SuSiE_summary.parquet")
            q = pl.read_parquet(tf.extractfile(member).read())
            p = q["variant_id"].str.split("_")
            q = q.with_columns(
                p.list.get(0).str.replace("chr", "").alias("chrom"),
                p.list.get(1).cast(pl.Int64).alias("pos"),
                p.list.get(2).alias("ref"), p.list.get(3).alias("alt"),
                pl.col("phenotype_id").str.replace(r"\.\d+$", "").alias("gene_id"),
                (pl.col("phenotype_id") + "_L" + pl.col("cs_id").cast(pl.Utf8)).alias("qtl_cs"),
                pl.lit(f"GTEx_v10_SuSiE:{t}").alias("qtl_context"),
                pl.lit(t).alias("tissue_label"))
            out.append(match(g, q.select("chrom", "pos", "ref", "alt", "gene_id", "gene_name",
                                         "qtl_cs", "cs_size", "pip", "qtl_context", "tissue_label")
                         .unique(subset=["qtl_cs", "chrom", "pos", "ref", "alt"])))
    return pl.concat(out)


def gene_names(ids, known):
    missing = [i for i in ids if i not in known]
    for k in range(0, len(missing), 1000):
        body = json.dumps({"ids": missing[k:k + 1000]}).encode()
        req = urllib.request.Request("https://rest.ensembl.org/lookup/id", data=body,
                                     headers={"Content-Type": "application/json",
                                              "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=120) as r:
            for gid, v in json.load(r).items():
                known[gid] = (v or {}).get("display_name") or gid
    return known


def category(ctx):
    src, rest = ctx.split(":", 1)
    parts = rest.split("|")
    label = parts[1] if src == "eQTLCat" else parts[0].replace("_", " ")
    if "skin" in label.lower():
        return "skin"
    if "fibroblast" in label.lower():
        return "other"
    if IMMUNE_RE.search(label) or re.search(r"\b(blood|spleen|LCL)\b", label, re.I):
        return "immune"
    return "other"


def main():
    g, loci = gwas_variants()
    cols = ["disease", "cs_uid", "gene_id", "qtl_context", "qtl_cs", "tissue_label", "pip",
            "cs_specific_prob", "cs_size_q", "v", "chrom"]
    ec = eqtl_catalogue(g).rename({"cs_size": "cs_size_q"}, strict=False)
    gt = gtex(g).rename({"cs_size": "cs_size_q"}, strict=False)
    both = pl.concat([ec.select(cols), gt.select(cols)], how="vertical_relaxed")
    clpp = (both.with_columns((pl.col("pip") * pl.col("cs_specific_prob")).alias("pp"))
                # ties in pp are broken by variant id so top_shared_variant does not depend on row order
                .sort(["pp", "v"], descending=[True, False], maintain_order=True)
                .group_by(["disease", "cs_uid", "gene_id", "qtl_context", "qtl_cs"], maintain_order=True)
                .agg(pl.col("pp").sum().alias("clpp"), pl.len().alias("n_shared_variants"),
                     pl.col("v").first().alias("top_shared_variant"),
                     pl.col("cs_size_q").first().alias("qtl_cs_size")))
    # name map: GTEx names + Ensembl lookup
    known = {}
    with tarfile.open(QTL / "GTEx_v10_SuSiE_eQTL.tar") as tf:
        for t in GTEX_TISSUES:
            q = pl.read_parquet(tf.extractfile(f"{t}.v10.eQTLs.SuSiE_summary.parquet").read(),
                                columns=["phenotype_id", "gene_name"])
            for pid, nm in q.unique().iter_rows():
                known[pid.split(".")[0]] = nm
    cache = WORK / "gene_names.json"
    if cache.exists():
        known.update(json.loads(cache.read_text()))
    known = gene_names(clpp["gene_id"].unique().to_list(), known)
    cache.write_text(json.dumps(known))
    clpp = clpp.with_columns(
        pl.col("gene_id").replace_strict(known, default=pl.col("gene_id")).alias("gene"),
        pl.col("qtl_context").map_elements(category, return_dtype=pl.Utf8).alias("qtl_category"))
    clpp = clpp.join(loci, on=["disease", "cs_uid"], how="left").with_columns(
        (pl.col("clpp") >= COLOC).alias("coloc"), (pl.col("clpp") >= STRONG).alias("strong"))
    # full key as tie-break: the row order of the output table is deterministic
    clpp = clpp.sort(["disease", "clpp", "cs_uid", "gene_id", "qtl_context", "qtl_cs"],
                     descending=[False, True, False, False, False, False], maintain_order=True)
    clpp.select("disease", "cs_uid", "lead_variant", "lead_rsid", "lead_p", "gwas_gws",
                "gwas_low_purity", "nearest_gene", "gene", "gene_id", "qtl_category", "qtl_context",
                "qtl_cs", "qtl_cs_size", "n_shared_variants", "top_shared_variant",
                pl.col("clpp").round(4), "coloc", "strong"
                ).write_csv(RES / "coloc_clpp.tsv", separator="\t")

    # candidate genes: robust GWAS CS only (lead p<5e-8, not low purity)
    good = clpp.filter(pl.col("coloc") & (pl.col("gwas_gws") == "true") &
                       (pl.col("gwas_low_purity") != "true"))
    pso_genes = set(good.filter(pl.col("disease") == "PSO")["gene"].to_list())
    ad_genes = set(good.filter(pl.col("disease") == "AD")["gene"].to_list())
    tables = []
    for dis, other in [("AD", pso_genes), ("PSO", ad_genes)]:
        t = (good.filter(pl.col("disease") == dis)
                 .group_by("gene", "gene_id")
                 .agg(pl.len().alias("n_coloc"),
                      pl.col("cs_uid").n_unique().alias("n_loci"),
                      pl.col("cs_uid").unique().sort().str.join(",").alias("loci"),
                      pl.col("lead_rsid").unique().sort().str.join(",").alias("lead_variants"),
                      pl.col("clpp").max().round(4).alias("max_clpp"),
                      pl.col("strong").sum().alias("n_strong"),
                      (pl.col("qtl_category") == "skin").sum().alias("n_skin"),
                      (pl.col("qtl_category") == "immune").sum().alias("n_immune"),
                      (pl.col("qtl_category") == "other").sum().alias("n_other"),
                      pl.col("qtl_context").unique().sort().str.join("; ").alias("contexts"))
                 .with_columns(pl.lit(dis).alias("disease"),
                               pl.col("gene").is_in(list(other)).alias(
                                   "also_in_PSO" if dis == "AD" else "also_in_AD"))
                 .sort(["max_clpp", "n_coloc", "gene", "gene_id"], descending=[True, True, False, False],
                       maintain_order=True))
        tables.append(t)
    tables[0].write_csv(RES / "candidate_genes.tsv", separator="\t")
    tables[1].write_csv(RES / "candidate_genes_pso.tsv", separator="\t")
    for dis in ["AD", "PSO"]:
        s = clpp.filter(pl.col("disease") == dis)
        print(dis, "pairs:", s.height, "coloc>=0.1:", s["coloc"].sum(), "strong>=0.5:", s["strong"].sum(),
              "| GWAS CS with any coloc:", s.filter(pl.col("coloc"))["cs_uid"].n_unique())
    print("AD genes:", len(ad_genes), "PSO genes:", len(pso_genes), "shared:", len(ad_genes & pso_genes))


if __name__ == "__main__":
    main()

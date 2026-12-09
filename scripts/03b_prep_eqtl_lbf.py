"""coloc v2, step b: eQTL-side SuSiE lbf for one eQTL Catalogue dataset.

Usage: python 03b_prep_eqtl_lbf.py QTD000311

Reads <flash>/genetics/qtl/lbf/QTDxxxxxx.lbf_variable.parquet lazily and keeps only
  * genes within +-500 kb of a FinnGen AD/PSO CS lead (work/cs_gene_window.parquet),
  * SuSiE components L that form a credible set in that dataset (eQTL Catalogue CS file),
  * variants inside the FinnGen fine-mapping regions of those CS.
Output: work/eqtl_lbf/QTDxxxxxx.tsv  (signal, gene_id, L, key, lbf)
        key = chrom:pos:alleles sorted, so ref/alt swaps still match.
"""
import sys
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import polars as pl

QTL = DATA_DIR / "genetics/qtl"
ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"


def allele_key(chrom, pos, a1, a2):
    lo = pl.min_horizontal(a1, a2)
    hi = pl.max_horizontal(a1, a2)
    return pl.concat_str([chrom, pos.cast(pl.Utf8), lo, hi], separator=":")


def main(ds):
    src = QTL / "lbf" / f"{ds}.lbf_variable.parquet"
    lf = pl.scan_parquet(src)
    schema = lf.collect_schema()
    lbf_cols = [c for c in schema.names() if c.startswith("lbf_variable")]

    win = pl.read_parquet(WORK / "cs_gene_window.parquet")
    genes = win["gene_id"].unique().to_list()
    cs = (pl.scan_parquet(QTL / "eQTL_Catalogue_r8-beta_cs_ge_190926.parquet")
            .filter(pl.col("dataset_id") == ds)
            .select("gene_id", "cs_id").unique().collect())
    cs = cs.with_columns(pl.col("cs_id").str.extract(r"_L(\d+)$").cast(pl.Int32).alias("L"))
    cs = cs.filter(pl.col("gene_id").is_in(genes))
    if cs.height == 0:
        print(ds, "no eQTL CS for window genes"); return

    # FinnGen regions as (chrom, start, end) to restrict variants
    g = pl.read_parquet(WORK / "gwas_lbf.parquet", columns=["cs_uid"]).unique()
    reg = g["cs_uid"].str.extract(r"^(chr[^_]+)").unique().to_list()
    reg = [(r.split(":")[0].replace("chr", ""), *map(int, r.split(":")[1].split("-"))) for r in reg]

    gene_col = "molecular_trait_id" if "molecular_trait_id" in schema.names() else "gene_id"
    chrom = pl.col("chromosome").cast(pl.Utf8).str.replace("chr", "")
    in_reg = pl.any_horizontal([(chrom == c) & pl.col("position").is_between(s, e) for c, s, e in reg])
    # Stream record batches and reduce each batch to the needed (gene, L) signals before keeping it:
    # an unpivot of the whole filtered table blew past the laptop's RAM on MAGE (93 M rows).
    import pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq
    keep_genes = cs["gene_id"].unique().to_list()
    gene_set = pa.array(keep_genes, type=pa.string())
    pool = pa.default_memory_pool()
    need = cs.select("gene_id", "L").unique()
    out = WORK / "eqtl_lbf"; out.mkdir(exist_ok=True)
    tmp = out / f"{ds}.tsv.part"
    n_rows, signals = 0, set()
    with open(tmp, "w") as fh:
        fh.write("signal\tgene_id\tL\tkey\tlbf\n")
        # read one row group at a time: pyarrow iter_batches kept all decoded data in its pool
        # (RSS grew ~0.6 GB per 100 batches, OOM on INTERVAL); read_row_group stays at ~0.2 GB
        pf = pq.ParquetFile(src)
        cols = [gene_col, "variant", "chromosome", "position", *lbf_cols]
        for rg in range(pf.num_row_groups):
            batch = pf.read_row_group(rg, columns=cols, use_threads=False)
            # cheap gene filter in Arrow first, so most batches never reach polars
            batch = batch.filter(pc.is_in(batch.column(gene_col), value_set=gene_set))
            if batch.num_rows == 0:
                continue
            b = pl.from_arrow(batch).filter(in_reg)
            del batch
            if b.height == 0:
                continue
            v = b["variant"].str.split("_")
            b = b.with_columns(allele_key(chrom, pl.col("position"), v.list.get(2), v.list.get(3)).alias("key"))
            long = (b.select(gene_col, "key", *lbf_cols)
                      .unpivot(index=[gene_col, "key"], on=lbf_cols, variable_name="L", value_name="lbf")
                      .with_columns(pl.col("L").str.extract(r"(\d+)$").cast(pl.Int32))
                      .rename({gene_col: "gene_id"})
                      .join(need, on=["gene_id", "L"], how="semi"))
            if long.height == 0:
                continue
            long = long.with_columns((pl.col("gene_id") + "_L" + pl.col("L").cast(pl.Utf8)).alias("signal"))
            long.select("signal", "gene_id", "L", "key", "lbf").write_csv(fh, separator="\t", include_header=False)
            n_rows += long.height; signals.update(long["signal"].unique().to_list())
            del b, long
            pool.release_unused()
    tmp.rename(out / f"{ds}.tsv")
    print(ds, "signals:", len(signals), "rows:", n_rows)

if __name__ == "__main__":
    main(sys.argv[1])

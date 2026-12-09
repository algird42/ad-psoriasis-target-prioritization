"""Step 8a: cut a +-1 Mb cis window from a deCODE (Ferkingstad 2021) pQTL file and FinnGen R13.

usage: 08a_cut_pqtl_window.py SEQID DECODE_FILE.gz [--delete-if-gt-1gb]
Gene and TSS come from work/pqtl_targets.tsv (built from Ferkingstad ST02, hg38).
Streams the gzip line by line (constant memory). Column names are detected from the header
(deCODE: Chrom, Pos, effectAllele, otherAllele, Beta, SE, N, ImpMAF / minus_log10_pval ...).
Writes (flash drive only; deCODE terms forbid redistributing these files):
  genetics/pqtl/windows/{SEQID}_{GENE}.pqtl.tsv
  genetics/pqtl/windows/{SEQID}_{GENE}.{AD,PSO}.finngen.tsv
"""
import gzip, sys, csv
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import pysam

ROOT = Path(__file__).resolve().parents[1]
DATA = DATA_DIR / "genetics"
OUT = DATA / "pqtl" / "windows"; OUT.mkdir(parents=True, exist_ok=True)
FLANK = 1_000_000
ALIASES = {"chrom": ["chrom", "chr", "chromosome"], "pos": ["pos", "position", "bp"],
           "ea": ["effectallele", "effect_allele", "a1"], "oa": ["otherallele", "other_allele", "a0", "a2"],
           "beta": ["beta"], "se": ["se", "sebeta"], "n": ["n"], "maf": ["impmaf", "maf", "eaf"],
           "rsid": ["rsids", "rsid", "name"]}


def find(header, key):
    low = [h.lower() for h in header]
    for a in ALIASES[key]:
        if a in low:
            return low.index(a)
    return None


def main():
    seqid, src = sys.argv[1], Path(sys.argv[2])
    tg = {r["seqid"]: r for r in csv.DictReader(open(ROOT / "work" / "pqtl_targets.tsv"), delimiter="\t")}[seqid]
    chrom, tss, gene = tg["chrom"], int(tg["tss"]), tg["gene"]
    lo, hi = max(1, tss - FLANK), tss + FLANK
    out = OUT / f"{seqid}_{gene}.pqtl.tsv"
    n = 0
    with gzip.open(src, "rt") as fh, open(out, "w") as fo:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {k: find(header, k) for k in ALIASES}
        missing = [k for k in ["chrom", "pos", "ea", "oa", "beta", "se"] if idx[k] is None]
        if missing:
            sys.exit(f"columns not found: {missing} in header {header}")
        fo.write("chrom\tpos\tea\toa\tbeta\tse\tn\tmaf\trsid\n")
        started = False
        for line in fh:
            f = line.rstrip("\n").split("\t")
            c = f[idx["chrom"]].replace("chr", "")
            if c != chrom:
                if started:
                    break  # file is sorted by chromosome: window passed
                continue
            p = int(f[idx["pos"]])
            if p < lo:
                continue
            if p > hi:
                started = True; continue
            started = True
            g = lambda k: f[idx[k]] if idx[k] is not None else "NA"
            fo.write("\t".join([c, str(p), g("ea"), g("oa"), g("beta"), g("se"), g("n"), g("maf"), g("rsid")]) + "\n")
            n += 1
    print(f"{seqid} {gene} chr{chrom}:{lo}-{hi} pQTL variants: {n}")
    for dis, trait in [("AD", "L12_ATOPIC"), ("PSO", "L12_PSORIASIS")]:
        tb = pysam.TabixFile(str(DATA / "finngen" / f"finngen_R13_{trait}.gz"))
        fo = OUT / f"{seqid}_{gene}.{dis}.finngen.tsv"
        with open(fo, "w") as w:
            w.write("chrom\tpos\tref\talt\tbeta\tse\taf\taf_cases\taf_controls\trsid\n")
            for line in tb.fetch(chrom.replace("X", "23"), lo - 1, hi):
                x = line.split("\t")
                w.write("\t".join([x[0], x[1], x[2], x[3], x[8], x[9], x[10], x[11], x[12].strip(), x[4]]) + "\n")
    if "--delete-if-gt-1gb" in sys.argv and src.stat().st_size > 1e9:
        src.unlink(); print("deleted full file", src.name)


if __name__ == "__main__":
    main()

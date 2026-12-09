"""Step 6: cis-MR, plasma protein -> AD / psoriasis (FinnGen R13).

Exposure instruments (cis only, +-1 Mb of the protein's gene), from published supplementary tables
saved on the flash drive (genetics/pqtl/):
  * UKB-PPP, Sun et al. 2023 Nature (Olink, EUR discovery n~34.5k): ST16 = conditionally independent
    SuSiE signals with conditional beta/SE (hg19 variant IDs, lifted to hg38 with the UCSC chain);
    kept if cis and -log10 P(cond) > 7.3. Effect allele = A1 (ALT) of the variant ID.
    Protein-altering flag from ST14 (lead in LD with a PAV of the same protein).
  * deCODE, Ferkingstad et al. 2021 Nat Genet (SomaScan, n~35.6k): ST02 sentinel + secondary
    (conditionally significant) cis pQTLs, hg38, beta(adj.) per SD for the minor allele; SE derived
    from beta and -log10 P(adj.). PAV flag from ST08 ("correlated PAV same gene").
Outcome: FinnGen R13 L12_ATOPIC / L12_PSORIASIS summary statistics read by tabix (pysam).
Harmonisation on hg38 chr:pos and alleles (swap -> sign flip); palindromic SNPs with MAF > 0.42 dropped.
Methods: Wald ratio (1 SNP, delta-method SE incl. exposure SE), IVW fixed effects (>=2),
MR-Egger and weighted median (>=3); Steiger directionality (R2 from z^2/(z^2+N)).
FDR (BH) over all protein x source tests, separately for AD and psoriasis.
Samples: UKB-PPP (UK), deCODE (Iceland), FinnGen (Finland) do not overlap.

Output: results/cis_mr.tsv, results/cis_mr_instruments.tsv
"""
import re
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import numpy as np, pandas as pd, pysam, openpyxl
from scipy import stats
from pyliftover import LiftOver

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
PQ = DATA_DIR / "genetics/pqtl"
FG = DATA_DIR / "genetics/finngen"
SUN = PQ / "Sun2023_UKBPPP_SupplTables_MOESM3.xlsx"
DEC = PQ / "Ferkingstad2021_deCODE_SupplTables_MOESM4.xlsx"
N_EXP = {"UKB-PPP": 34557, "deCODE": 35559}
N_OUT = 500348  # FinnGen R13 total sample size (approx., used only for Steiger R2)
P_INST = 5e-8


def sheet(path, name, header_row):
    ws = openpyxl.load_workbook(path, read_only=True)[name]
    rows = list(ws.iter_rows(min_row=header_row, values_only=True))
    cols = [str(c).replace("\n", " ").strip() if c is not None else f"c{i}" for i, c in enumerate(rows[0])]
    return pd.DataFrame(rows[1:], columns=cols)


def candidates():
    v2 = pd.read_csv(RES / "candidate_genes_v2.tsv", sep="\t")
    old = pd.concat([pd.read_csv(RES / f, sep="\t") for f in ["candidate_genes.tsv", "candidate_genes_pso.tsv"]])
    t3 = pd.read_csv(RES / "coloc_lbf.tsv", sep="\t")
    t3 = t3[(t3["coloc_0.8"]) & (t3.gwas_robust) & (t3.tier == "tier3")]
    g = pd.concat([v2[["gene", "gene_id"]], old[["gene", "gene_id"]], t3[["gene", "gene_id"]]]).drop_duplicates()
    return g


def sun_instruments(genes):
    st16 = sheet(SUN, "ST16", 5)
    st16.columns = ["protein", "variant", "rsid", "pip", "log10bf", "beta", "se", "mlogp", "alt_freq", "cis_trans",
                    "region", "ld_other", "cs_size", "cs_ids", "cs_rsids", "cs_pips"][:len(st16.columns)] + \
        list(st16.columns[16:])
    st16 = st16[st16.protein.notna()]
    st16["gene"] = st16.protein.str.split(":").str[0]
    st16 = st16[(st16.cis_trans == "cis") & st16.gene.isin(genes)]
    st16 = st16[pd.to_numeric(st16.mlogp, errors="coerce") > -np.log10(P_INST)]
    lo = LiftOver(str(PQ / "hg19ToHg38.over.chain.gz"))
    rows = []
    for r in st16.itertuples():
        c, p, a0, a1 = r.variant.split(":")[:4]
        hit = lo.convert_coordinate(f"chr{c}", int(p) - 1)
        if not hit:
            continue
        rows.append(dict(source="UKB-PPP", gene=r.gene, protein=r.protein, rsid=r.rsid, chrom=c.replace("23", "X"),
                         pos=hit[0][1] + 1, ea=a1, oa=a0, eaf=float(r.alt_freq), bx=float(r.beta), sx=float(r.se),
                         mlogp=float(r.mlogp)))
    ins = pd.DataFrame(rows)
    st14 = sheet(SUN, "ST14", 3)
    pav = set(zip(st14["UKBPPP ProteinID"], st14["rsID (lead variant)"]))
    ins["pav_flag"] = [(p, r) in pav for p, r in zip(ins.protein, ins.rsid)]
    return ins


def decode_instruments(genes):
    st = sheet(DEC, "ST02", 3)
    st.columns = [re.sub(r"\s+", " ", c) for c in st.columns]
    st = st[(st["cis/ trans"] == "cis") & st["gene (prot.)"].isin(genes)].copy()
    mlogp = pd.to_numeric(st["-Log10(P) (adj.)"], errors="coerce")
    beta = pd.to_numeric(st["beta (adj.)"], errors="coerce")
    z = stats.norm.isf(np.power(10.0, -mlogp.clip(upper=300)) / 2)
    st8 = sheet(DEC, "ST08", 3)
    st8.columns = [re.sub(r"\s+", " ", c) for c in st8.columns]
    pavcol = [c for c in st8.columns if c.startswith("Corre-lated PAV (same")][0]
    pav = set(zip(st8["SeqId"], st8["Variant"], st8[pavcol]))
    rows = []
    for (_, r), b, zz, lp in zip(st.iterrows(), beta, z, mlogp):
        if not np.isfinite(b) or not np.isfinite(zz) or zz == 0 or lp < -np.log10(P_INST):
            continue
        maf = float(r["MAF (%)"]) / 100
        rows.append(dict(source="deCODE", gene=r["gene (prot.)"], protein=f"{r['gene (prot.)']}:{r['SeqId']}",
                         rsid=r["variant"], chrom=str(r["chr (var.)"]).replace("chr", ""), pos=int(r["pos (var.)"]),
                         ea=r["Amin"], oa=r["Amaj"], eaf=maf, bx=float(b), sx=abs(float(b)) / zz, mlogp=float(lp),
                         pav_flag=(r["SeqId"], r["variant"], "Y") in pav))
    return pd.DataFrame(rows)


def outcome(ins, trait):
    tb = pysam.TabixFile(str(FG / f"finngen_R13_{trait}.gz"))
    by, sy, ok = [], [], []
    for r in ins.itertuples():
        b = s = np.nan; status = "missing"
        try:
            for line in tb.fetch(r.chrom.replace("X", "23"), r.pos - 1, r.pos):
                f = line.split("\t")
                ref, alt = f[2], f[3]
                if {ref, alt} != {r.ea, r.oa}:
                    continue
                pal = {r.ea, r.oa} in ({"A", "T"}, {"C", "G"})
                if pal and 0.42 < min(r.eaf, 1 - r.eaf):
                    status = "palindromic_maf>0.42"; break
                sign = 1 if alt == r.ea else -1
                b, s, status = sign * float(f[8]), float(f[9]), "ok"
                break
        except ValueError:
            pass
        by.append(b); sy.append(s); ok.append(status)
    out = ins.copy(); out["by"], out["sy"], out["outcome_status"] = by, sy, ok
    return out


def weighted_median(b, se):
    w = 1 / se ** 2; o = np.argsort(b); b, w = b[o], w[o]
    cw = (np.cumsum(w) - 0.5 * w) / w.sum()
    return np.interp(0.5, cw, b)


def mr(d):
    bx, sx, by, sy = d.bx.values, d.sx.values, d.by.values, d.sy.values
    n = len(d)
    res = dict(n_snp=n, F_mean=float(np.mean((bx / sx) ** 2)), F_min=float(np.min((bx / sx) ** 2)))
    if n == 1:
        b = by[0] / bx[0]
        se = np.sqrt(sy[0] ** 2 / bx[0] ** 2 + by[0] ** 2 * sx[0] ** 2 / bx[0] ** 4)
        res.update(method="Wald ratio", beta=b, se=se)
    else:
        w = bx ** 2 / sy ** 2
        b = np.sum(w * by / bx) / np.sum(w); se = 1 / np.sqrt(np.sum(w))
        q = np.sum(w * (by / bx - b) ** 2)
        se_re = se * np.sqrt(max(1.0, q / (n - 1)))  # multiplicative random effects (sensitivity)
        res.update(method="IVW (fixed)", beta=b, se=se, Q=q, Q_p=stats.chi2.sf(q, n - 1),
                   p_ivw_random=2 * stats.norm.sf(abs(b / se_re)))
        if n >= 3:
            sgn = np.sign(bx); X = np.abs(bx); Y = by * sgn
            W = 1 / sy ** 2
            A = np.vstack([np.ones(n), X]).T
            coef, *_ = np.linalg.lstsq(A * np.sqrt(W)[:, None], Y * np.sqrt(W), rcond=None)
            resid = Y - A @ coef; sig2 = max(1, np.sum(W * resid ** 2) / (n - 2))
            cov = np.linalg.inv(A.T @ (A * W[:, None])) * sig2
            res.update(egger_beta=coef[1], egger_se=np.sqrt(cov[1, 1]), egger_intercept=coef[0],
                       egger_int_p=2 * stats.t.sf(abs(coef[0] / np.sqrt(cov[0, 0])), n - 2),
                       wm_beta=weighted_median(by / bx, np.abs(sy / bx)))
    res["p"] = 2 * stats.norm.sf(abs(res["beta"] / res["se"]))
    # Steiger: variance explained in exposure vs outcome
    zx, zy = bx / sx, by / sy
    r2x = np.sum(zx ** 2 / (zx ** 2 + N_EXP[d.source.iloc[0]]))
    r2y = np.sum(zy ** 2 / (zy ** 2 + N_OUT))
    res.update(r2_exposure=r2x, r2_outcome=r2y, steiger_correct_direction=bool(r2x > r2y))
    return res


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def main():
    cand = candidates(); genes = set(cand.gene)
    ins = pd.concat([sun_instruments(genes), decode_instruments(genes)], ignore_index=True)
    print("candidate genes:", len(genes), "| with cis-pQTL: UKB-PPP",
          ins[ins.source == "UKB-PPP"].gene.nunique(), "deCODE", ins[ins.source == "deCODE"].gene.nunique(),
          "any", ins.gene.nunique())
    allins, rows = [], []
    for dis, trait in [("AD", "L12_ATOPIC"), ("PSO", "L12_PSORIASIS")]:
        o = outcome(ins, trait); o["disease"] = dis; allins.append(o)
        for (src, prot), d in o[o.outcome_status == "ok"].groupby(["source", "protein"]):
            r = mr(d)
            r.update(disease=dis, source=src, protein=prot, gene=d.gene.iloc[0],
                     instruments=",".join(d.rsid), any_pav_instrument=bool(d.pav_flag.any()))
            rows.append(r)
    res = pd.DataFrame(rows)
    res["OR_per_SD"] = np.exp(res.beta)
    res["OR_lo"] = np.exp(res.beta - 1.96 * res.se); res["OR_hi"] = np.exp(res.beta + 1.96 * res.se)
    res["FDR"] = np.nan
    for dis in ["AD", "PSO"]:
        m = res.disease == dis
        res.loc[m, "FDR"] = bh(res.loc[m, "p"])
    # flags: CI spanning >10-fold (imprecise, tiny exposure effect) and heterogeneity
    res["flag_imprecise"] = (res.OR_hi / res.OR_lo) > 10
    res["flag_heterogeneity"] = res.Q_p < 0.05
    res["direction"] = np.where(res.beta > 0, "higher protein -> higher risk", "higher protein -> lower risk")
    # agreement UKB-PPP vs deCODE for the same gene
    agree = {}
    for (dis, g), d in res.groupby(["disease", "gene"]):
        if d.source.nunique() == 2:
            s = d.groupby("source").apply(lambda x: np.sign(x.loc[x.p.idxmin(), "beta"]), include_groups=False)
            agree[(dis, g)] = "same direction" if s.nunique() == 1 else "opposite"
    res["ukbppp_vs_decode"] = [agree.get((d, g), "one source only") for d, g in zip(res.disease, res.gene)]
    cols = ["disease", "gene", "protein", "source", "n_snp", "method", "OR_per_SD", "OR_lo", "OR_hi", "p", "FDR",
            "direction", "flag_imprecise", "flag_heterogeneity", "p_ivw_random", "F_mean", "F_min", "Q", "Q_p", "egger_beta", "egger_se", "egger_intercept", "egger_int_p",
            "wm_beta", "steiger_correct_direction", "r2_exposure", "r2_outcome", "any_pav_instrument",
            "ukbppp_vs_decode", "instruments"]
    res = res.reindex(columns=cols).sort_values(["disease", "p"])
    res.to_csv(RES / "cis_mr.tsv", sep="\t", index=False)
    pd.concat(allins).to_csv(RES / "cis_mr_instruments.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(res[res.FDR < 0.05][["disease", "gene", "source", "n_snp", "OR_per_SD", "OR_lo", "OR_hi", "p", "FDR",
                               "steiger_correct_direction", "any_pav_instrument", "ukbppp_vs_decode"]].to_string(index=False))
    print("tests:", res.groupby("disease").size().to_dict(), "FDR<0.05:", res[res.FDR < 0.05].groupby("disease").size().to_dict())
    print("genes without cis-pQTL:", sorted(genes - set(ins.gene)))


if __name__ == "__main__":
    main()

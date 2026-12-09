# OPTIONAL branch (deCODE needs a download form + emailed token; not run). Default source: 08_coloc_pqtl.R (public FinnGen pQTL).
# Step 8: coloc pQTL (deCODE, Ferkingstad 2021) vs FinnGen R13 AD / psoriasis, +-1 Mb cis windows.
# usage: Rscript 08_coloc_pqtl.R            (all windows in genetics/pqtl/windows/)
# Inputs: windows cut by 08a_cut_pqtl_window.py.
# 1) coloc.abf (single causal variant), p1 = p2 = 1e-4, p12 = 5e-6 (sensitivity 1e-5).
#    pQTL: quant, beta per SD, sdY = 1. FinnGen: cc, s = case fraction estimated from
#    af = s*af_cases + (1-s)*af_controls over common variants.
# 2) coloc.bf_bf: FinnGen SuSiE lbf of each credible set in the window (lbf_variable{cs})
#    vs the pQTL single-effect ABF lbf vector (allows several GWAS signals in the window).
# Alleles harmonised by chrom:pos + sorted alleles; beta flipped when effect allele = FinnGen ref.
# Output: results/coloc_pqtl_decode.tsv
suppressMessages({.libPaths(c("~/R/library", .libPaths())); library(coloc); library(data.table)})
DATA <- Sys.getenv("ADPRIO_DATA", unset = "")
if (DATA == "") DATA <- trimws(sub("^data_dir:", "", grep("^data_dir:", readLines("config.yaml"), value = TRUE)[1]))
W <- file.path(DATA, "genetics/pqtl/windows")
FG <- file.path(DATA, "genetics/finngen")
RES <- file.path(normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")), "results")
TRAIT <- c(AD = "L12_ATOPIC", PSO = "L12_PSORIASIS")

key <- function(ch, pos, a, b) paste(ch, pos, pmin(a, b), pmax(a, b), sep = ":")

susie_lbf <- function(dis, chrom, lo, hi) {
  f <- file.path(FG, sprintf("finngen_R13_%s.SUSIE.snp.bgz", TRAIT[[dis]]))
  TB <- { tb <- Sys.which("tabix"); if (tb == "") tb <- path.expand("~/miniconda3/envs/adprio/bin/tabix"); tb }
  cmd <- sprintf("%s %s chr%s:%d-%d 2>/dev/null", TB, f, chrom, lo, hi)
  x <- tryCatch(fread(cmd = cmd, header = FALSE, sep = "\t"), error = function(e) NULL)
  if (is.null(x) || nrow(x) == 0) return(NULL)
  hdr <- names(fread(cmd = sprintf("zcat %s | head -1", f)))
  setnames(x, hdr[seq_len(ncol(x))]); x
}

out <- list()
for (pf in list.files(W, pattern = "\\.pqtl\\.tsv$", full.names = TRUE)) {
  id <- sub("\\.pqtl\\.tsv$", "", basename(pf)); gene <- sub("^[0-9]+_[0-9]+_", "", id)
  pq <- fread(pf); pq <- pq[is.finite(beta) & is.finite(se) & se > 0]
  pq[, key := key(chrom, pos, ea, oa)]; pq <- unique(pq, by = "key")
  for (dis in names(TRAIT)) {
    gf <- file.path(W, sprintf("%s.%s.finngen.tsv", id, dis)); if (!file.exists(gf)) next
    gw <- fread(gf); gw[, key := key(chrom, pos, ref, alt)]; gw <- unique(gw, by = "key")
    m <- merge(pq, gw, by = "key", suffixes = c(".p", ".g"))
    m[, bp := ifelse(ea == alt, beta.p, -beta.p)]          # pQTL beta on FinnGen alt allele
    m <- m[is.finite(bp) & is.finite(beta.g) & se.g > 0 & af > 0 & af < 1]
    if (nrow(m) < 50) next
    cm <- m[af > 0.05 & af < 0.95 & abs(af_cases - af_controls) > 0.01]
    s <- median((cm$af - cm$af_controls) / (cm$af_cases - cm$af_controls), na.rm = TRUE)
    if (!is.finite(s) || s <= 0 || s >= 1) s <- 0.05
    nP <- if ("n" %in% names(m) && is.numeric(m$n)) median(m$n, na.rm = TRUE) else 35559
    if (!is.finite(nP)) nP <- 35559
    d1 <- list(beta = m$bp, varbeta = m$se.p^2, type = "quant", sdY = 1, N = nP, snp = m$key, MAF = pmin(m$af, 1 - m$af))
    d2 <- list(beta = m$beta.g, varbeta = m$se.g^2, type = "cc", s = s, snp = m$key, MAF = pmin(m$af, 1 - m$af))
    r1 <- suppressMessages(coloc.abf(d1, d2, p12 = 5e-6)); r2 <- suppressMessages(coloc.abf(d1, d2, p12 = 1e-5))
    top <- r1$results[which.max(r1$results$SNP.PP.H4), "snp"]
    row <- data.table(disease = dis, gene = gene, seqid = sub("_[^_]+$", "", id), method = "coloc.abf", gwas_cs = NA_character_,
                      n_snp = nrow(m), case_frac = round(s, 4),
                      PP.H0 = r1$summary[["PP.H0.abf"]], PP.H1 = r1$summary[["PP.H1.abf"]], PP.H2 = r1$summary[["PP.H2.abf"]],
                      PP.H3 = r1$summary[["PP.H3.abf"]], PP.H4 = r1$summary[["PP.H4.abf"]], PP.H4_p12_1e5 = r2$summary[["PP.H4.abf"]],
                      top_snp = top, min_p_pqtl = min(2 * pnorm(-abs(m$bp / m$se.p))), min_p_gwas = min(2 * pnorm(-abs(m$beta.g / m$se.g))))
    out[[length(out) + 1]] <- row
    # coloc.bf_bf against FinnGen SuSiE credible sets overlapping the window
    lo <- min(m$pos.p); hi <- max(m$pos.p); ch <- m$chrom.p[1]
    su <- susie_lbf(dis, ch, lo, hi)
    if (!is.null(su)) {
      su <- su[cs > 0]
      if (nrow(su) > 0) {
        abf_p <- coloc:::approx.bf.estimates(z = m$bp / m$se.p, V = m$se.p^2, type = "quant", sdY = 1)$lABF
        lp <- setNames(abf_p, m$key)
        al <- tstrsplit(su$v, ":")
        for (reg_cs in unique(paste(su$region, su$cs))) {
          rg <- strsplit(reg_cs, " ")[[1]]; csn <- as.integer(rg[2])
          full <- susie_lbf(dis, ch, lo, hi); full <- full[region == rg[1]]
          a <- tstrsplit(full$v, ":"); full[, key := key(a[[1]], a[[2]], a[[3]], a[[4]])]
          lg <- setNames(as.numeric(full[[paste0("lbf_variable", csn)]]), full$key)
          sh <- intersect(names(lg), names(lp)); if (length(sh) < 50) next
          bf <- suppressMessages(coloc.bf_bf(matrix(lp[sh], 1, dimnames = list("pqtl", sh)),
                                             matrix(lg[sh], 1, dimnames = list("gwas", sh)), p12 = 5e-6))
          bf2 <- suppressMessages(coloc.bf_bf(matrix(lp[sh], 1, dimnames = list("pqtl", sh)),
                                              matrix(lg[sh], 1, dimnames = list("gwas", sh)), p12 = 1e-5))
          out[[length(out) + 1]] <- data.table(disease = dis, gene = gene, seqid = sub("_[^_]+$", "", id), method = "coloc.bf_bf (SuSiE)",
                                               gwas_cs = reg_cs, n_snp = length(sh), case_frac = NA_real_,
                                               PP.H0 = bf$summary$PP.H0.abf, PP.H1 = bf$summary$PP.H1.abf, PP.H2 = bf$summary$PP.H2.abf,
                                               PP.H3 = bf$summary$PP.H3.abf, PP.H4 = bf$summary$PP.H4.abf,
                                               PP.H4_p12_1e5 = bf2$summary$PP.H4.abf, top_snp = bf$summary$hit2,
                                               min_p_pqtl = NA_real_, min_p_gwas = NA_real_)
        }
      }
    }
    cat(sprintf("%s %s abf PP.H4=%.3f (n=%d, s=%.3f)\n", gene, dis, row$PP.H4, nrow(m), s))
  }
}
res <- rbindlist(out, fill = TRUE)
fwrite(res, file.path(RES, "coloc_pqtl_decode.tsv"), sep = "\t")
print(res[, .(disease, gene, method, gwas_cs, n_snp, PP.H3 = round(PP.H3, 3), PP.H4 = round(PP.H4, 3), PP.H4_p12_1e5 = round(PP.H4_p12_1e5, 3))])

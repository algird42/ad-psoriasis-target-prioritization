# Step 8: coloc of plasma pQTL vs FinnGen R13 AD / psoriasis, cis windows (gene +-1 Mb).
# pQTL source (default, no registration): public FinnGen proteomics release 2023_03_02
#   (Olink Explore 3072 n=619, SomaScan v4.1 n=828; R10 imputed genotypes, hg38, same variant IDs as R13).
#   Downloaded by scripts/download/finngen_pqtl.sh to genetics/pqtl/finngen/{windows,susie}.
#   (Optional deCODE branch: 08_coloc_pqtl_decode.R.)
# Methods
#  1) coloc.bf_bf: each pQTL SuSiE credible set (region overlapping the cis window) x each FinnGen R13
#     GWAS SuSiE credible set in the window; lbf vectors over shared variants (>= 50).
#  2) coloc.abf on the full-summary-stat window (single causal variant; pQTL quant sdY = 1 after
#     inverse-normal transform; GWAS cc with case fraction estimated from af_cases/af_controls).
#  Priors p1 = p2 = 1e-4, p12 = 5e-6 (sensitivity 1e-5); thresholds PP.H4 >= 0.8 (0.5).
# Caveats: pQTL n is small (619 / 828) -> lack of colocalisation is weak evidence; the pQTL samples
#   are a subset of FinnGen (overlap matters for MR, not much for coloc) -> no MR on these data.
# Output: results/coloc_pqtl.tsv
suppressMessages({.libPaths(c("~/R/library", .libPaths())); library(coloc); library(data.table)})
args <- commandArgs(FALSE)
ROOT <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", args, value = TRUE))), ".."))
DATA <- Sys.getenv("ADPRIO_DATA", unset = "")
if (DATA == "") DATA <- trimws(sub("^data_dir:", "", grep("^data_dir:", readLines("config.yaml"), value = TRUE)[1]))
PQ <- file.path(DATA, "genetics/pqtl/finngen")
FG <- file.path(DATA, "genetics/finngen")
TB <- { tb <- Sys.which("tabix"); if (tb == "") tb <- path.expand("~/miniconda3/envs/adprio/bin/tabix"); tb }
TRAIT <- c(AD = "L12_ATOPIC", PSO = "L12_PSORIASIS")
FLANK <- 1e6
key <- function(ch, pos, a, b) paste(sub("^chr", "", ch), pos, pmin(a, b), pmax(a, b), sep = ":")
tbx <- function(f, region, header_from = NULL) {
  x <- tryCatch(suppressWarnings(fread(cmd = sprintf("%s %s %s 2>/dev/null", TB, f, region), header = FALSE, sep = "\t")),
                error = function(e) NULL)
  if (is.null(x) || nrow(x) == 0) return(NULL)
  if (!is.null(header_from)) setnames(x, names(fread(cmd = sprintf("zcat %s | head -1", header_from)))[seq_len(ncol(x))])
  x
}
susie_cs <- function(f, chrom, lo, hi) {           # all variants of SuSiE regions overlapping [lo,hi]; one lbf column per CS
  x <- tbx(f, sprintf("chr%s:%d-%d", chrom, lo, hi), header_from = f)
  if (is.null(x)) return(NULL)
  css <- unique(x[cs > 0, .(region, cs)])
  if (nrow(css) == 0) return(NULL)
  out <- list()
  for (i in seq_len(nrow(css))) {
    rg <- css$region[i]; k <- css$cs[i]
    p <- as.numeric(strsplit(sub("^chr[^:]+:", "", rg), "-")[[1]])
    y <- tbx(f, sprintf("chr%s:%d-%d", chrom, p[1], p[2]), header_from = f)[region == rg]
    lead <- y[cs == k][which.max(prob)]
    out[[i]] <- list(id = sprintf("%s|cs%d", rg, k), lead = lead$rsid, lead_pos = lead$position,
                     low_purity = isTRUE(as.logical(y[cs == k]$low_purity[1])),
                     lbf = setNames(as.numeric(y[[paste0("lbf_variable", k)]]), key(y$chromosome, y$position, y$allele1, y$allele2)))
  }
  out
}
bfbf <- function(a, b, p12) {
  sh <- intersect(names(a), names(b)); if (length(sh) < 50) return(NULL)
  r <- suppressWarnings(suppressMessages(coloc.bf_bf(matrix(a[sh], 1, dimnames = list("p", sh)),
                                                     matrix(b[sh], 1, dimnames = list("g", sh)), p12 = p12)))
  list(s = r$summary, n = length(sh))
}

probes <- fread(file.path(ROOT, "work", "finngen_pqtl_probes.tsv"))
rows <- list()
for (i in seq_len(nrow(probes))) {
  pr <- probes[i]; plat <- pr$platform; probe <- pr$probe; gene <- pr$geneName; ch <- as.character(pr$chr2)
  lo <- max(1, pr$start - FLANK); hi <- pr$end + FLANK
  wf <- file.path(PQ, "windows", sprintf("%s_%s_%s.tsv", plat, probe, gene))
  sf <- file.path(PQ, "susie", sprintf("%s_%s.SUSIE.snp.bgz", plat, probe))
  pcs <- if (file.exists(sf)) susie_cs(sf, ch, lo, hi) else NULL
  pw <- if (file.exists(wf) && file.size(wf) > 0) fread(wf, header = FALSE,
          col.names = c("CHR", "POS", "ID", "REF", "ALT", "ALT_FREQ", "BETA", "SE", "T", "P", "N")) else NULL
  min_p_pqtl <- if (!is.null(pw)) min(pw$P, na.rm = TRUE) else NA
  for (dis in names(TRAIT)) {
    gfile <- file.path(FG, sprintf("finngen_R13_%s.gz", TRAIT[[dis]]))
    sfile <- file.path(FG, sprintf("finngen_R13_%s.SUSIE.snp.bgz", TRAIT[[dis]]))
    base <- data.table(disease = dis, gene = gene, platform = plat, probe = probe, n_pqtl = if (plat == "Olink") 619L else 828L,
                       min_p_pqtl_cis = min_p_pqtl, n_pqtl_cs = length(pcs))
    # 1) coloc.bf_bf (SuSiE x SuSiE)
    gcs <- susie_cs(sfile, ch, lo, hi)
    for (a in pcs) for (b in gcs) {
      r1 <- bfbf(a$lbf, b$lbf, 5e-6); r2 <- bfbf(a$lbf, b$lbf, 1e-5); if (is.null(r1)) next
      rows[[length(rows) + 1]] <- cbind(base, data.table(method = "coloc.bf_bf", pqtl_cs = a$id, pqtl_lead = a$lead,
        pqtl_low_purity = a$low_purity, gwas_cs = b$id, gwas_lead = b$lead, n_snp = r1$n,
        PP.H3 = r1$s$PP.H3.abf, PP.H4 = r1$s$PP.H4.abf, PP.H4_p12_1e5 = r2$s$PP.H4.abf, hit_pqtl = r1$s$hit1, hit_gwas = r1$s$hit2))
    }
    # 2) coloc.abf on the window
    if (!is.null(pw)) {
      gw <- tbx(gfile, sprintf("%s:%d-%d", ch, lo, hi))
      if (!is.null(gw)) {
        setnames(gw, 1:13, c("chrom", "pos", "ref", "alt", "rsid", "nearest", "p", "mlogp", "beta", "se", "af", "af_cases", "af_controls"))
        gw[, k := key(chrom, pos, ref, alt)]; pw[, k := key(CHR, POS, REF, ALT)]
        m <- merge(unique(pw, by = "k"), unique(gw, by = "k"), by = "k")
        m[, bp := ifelse(ALT == alt, BETA, -BETA)]
        m <- m[is.finite(bp) & SE > 0 & is.finite(beta) & se > 0 & af > 0 & af < 1]
        if (nrow(m) >= 50) {
          cm <- m[af > 0.05 & af < 0.95 & abs(af_cases - af_controls) > 0.01]
          s <- median((cm$af - cm$af_controls) / (cm$af_cases - cm$af_controls), na.rm = TRUE)
          if (!is.finite(s) || s <= 0 || s >= 1) s <- 0.05
          maf <- pmin(m$af, 1 - m$af)
          d1 <- list(beta = m$bp, varbeta = m$SE^2, type = "quant", sdY = 1, N = median(m$N), snp = m$k, MAF = maf)
          d2 <- list(beta = m$beta, varbeta = m$se^2, type = "cc", s = s, snp = m$k, MAF = maf)
          r1 <- suppressWarnings(suppressMessages(coloc.abf(d1, d2, p12 = 5e-6)))
          r2 <- suppressWarnings(suppressMessages(coloc.abf(d1, d2, p12 = 1e-5)))
          rows[[length(rows) + 1]] <- cbind(base, data.table(method = "coloc.abf", n_snp = nrow(m), case_frac = round(s, 4),
            PP.H3 = r1$summary[["PP.H3.abf"]], PP.H4 = r1$summary[["PP.H4.abf"]], PP.H4_p12_1e5 = r2$summary[["PP.H4.abf"]],
            hit_gwas = r1$results$snp[which.max(r1$results$SNP.PP.H4)], min_p_gwas_window = min(m$p)))
        }
      }
    }
  }
  cat(sprintf("%s %s %s: pQTL CS %d, min cis p %.2g\n", gene, plat, probe, length(pcs), min_p_pqtl))
}
res <- rbindlist(rows, fill = TRUE)
res[, coloc_0.8 := PP.H4 >= 0.8]; res[, coloc_0.5 := PP.H4 >= 0.5]
setorder(res, disease, -PP.H4)
fwrite(res, file.path(ROOT, "results", "coloc_pqtl.tsv"), sep = "\t")
print(res[PP.H4 >= 0.5, .(disease, gene, platform, probe, method, gwas_cs, n_snp, PP.H3 = round(PP.H3, 3), PP.H4 = round(PP.H4, 3), PP.H4_p12_1e5 = round(PP.H4_p12_1e5, 3))])

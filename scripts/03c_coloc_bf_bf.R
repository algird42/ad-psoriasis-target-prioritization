# coloc v2, step c: coloc.bf_bf on SuSiE lbf vectors (GWAS CS x eQTL CS signal), no LD needed.
# Usage: Rscript 03c_coloc_bf_bf.R QTD000311
# Input : work/gwas_lbf.tsv (disease, cs_uid, key, lbf), work/cs_gene_window.tsv,
#         work/eqtl_lbf/<ds>.tsv (signal, gene_id, L, key, lbf)
# Output: work/coloc_lbf/<ds>.tsv  one row per GWAS CS x eQTL signal, PP.H0..H4 for p12 = 5e-6 and 1e-5
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({ library(data.table); library(coloc) })

args <- commandArgs(TRUE); ds <- args[1]
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
work <- file.path(root, "work")
eq_file <- file.path(work, "eqtl_lbf", paste0(ds, ".tsv"))
if (!file.exists(eq_file)) quit(save = "no")
eq  <- unique(fread(eq_file), by = c("signal", "key"))  # batches may repeat a variant
gw  <- fread(file.path(work, "gwas_lbf.tsv"))
win <- fread(file.path(work, "cs_gene_window.tsv"))
win <- win[gene_id %in% eq$gene_id]
setkey(eq, signal); setkey(gw, disease, cs_uid)

P1 <- 1e-4; P2 <- 1e-4; P12 <- c(5e-6, 1e-5)
res <- list()
pairs <- unique(win[, .(disease, cs_uid)])
for (i in seq_len(nrow(pairs))) {
  dis <- pairs$disease[i]; cs <- pairs$cs_uid[i]
  g <- gw[.(dis, cs)]
  bf1 <- setNames(g$lbf, g$key)
  for (gid in unique(win[disease == dis & cs_uid == cs, gene_id])) {
    for (sig in unique(eq[gene_id == gid, signal])) {
      e <- eq[.(sig)]
      bf2 <- setNames(e$lbf, e$key)
      shared <- intersect(names(bf1), names(bf2))
      if (length(shared) < 10) next
      row <- list(disease = dis, cs_uid = cs, dataset_id = ds, gene_id = gid, signal = sig,
                  nsnps = length(shared))
      for (p12 in P12) {
        r <- suppressMessages(suppressWarnings(
          coloc.bf_bf(bf1, bf2, p1 = P1, p2 = P2, p12 = p12, overlap.min = 0.5, trim_by_posterior = TRUE)))
        s <- r$summary
        if (is.null(s) || nrow(s) == 0) next
        tag <- if (p12 == 5e-6) "" else "_p12_1e5"
        row[[paste0("PP.H3", tag)]] <- s$PP.H3.abf[1]
        row[[paste0("PP.H4", tag)]] <- s$PP.H4.abf[1]
        if (tag == "") row$hit_snp <- s$hit2[1]
      }
      if (!is.null(row$PP.H4)) res[[length(res) + 1]] <- row
    }
  }
}
out <- rbindlist(res, fill = TRUE)
dir.create(file.path(work, "coloc_lbf"), showWarnings = FALSE)
fwrite(out, file.path(work, "coloc_lbf", paste0(ds, ".tsv")), sep = "\t")
cat(ds, "pairs:", nrow(out), " PP.H4>=0.8:", sum(out$PP.H4 >= 0.8, na.rm = TRUE), "\n")

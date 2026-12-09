# Step 9h: RCTD (spacexr) deconvolution of Visium sections, doublet_mode = "full".
# Inputs from 09_spatial_rctd_prep.py (work/spatial/rctd/): Reynolds 2021 reference (16 types, <= 1000 cells
# per type, raw counts, 3046 informative genes) and one MatrixMarket file per section x patient.
# Each section is run on its own (RCTD fits the platform effect per section), skipped if already done.
# Usage: Rscript scripts/09d_deconv_rctd.R [max_cores] [units_file]
#   max_cores default 1 (each extra worker adds ~1 GB; 4 workers plus the desktop exhausted 15 GB RAM).
#   units_file: optional list of sections to run (default work/spatial/rctd/units_paired.txt = AD / psoriasis
#   patients with both lesional and non-lesional sections; other sections are not needed for the paired tests).
# Output: work/spatial/rctd/out/<section>_weights.tsv (normalised weights per spot)
suppressMessages({ library(spacexr); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 1L
ufile <- if (length(args) >= 2) args[2] else "work/spatial/rctd/units_paired.txt"
D <- "work/spatial/rctd"; O <- file.path(D, "out"); dir.create(O, showWarnings = FALSE)
genes <- readLines(file.path(D, "genes.tsv"))
rc <- read.delim(file.path(D, "reference_cells.tsv"))
R <- as(readMM(file.path(D, "reference.mtx")), "CsparseMatrix"); dimnames(R) <- list(genes, rc$cell)
ref <- Reference(R, factor(setNames(rc$type, rc$cell)), setNames(rc$nUMI, rc$cell), n_max_cells = 1000)
rm(R); invisible(gc())
units <- if (file.exists(ufile)) readLines(ufile) else sub("_spots\\.tsv$", "", list.files(D, pattern = "_spots\\.tsv$"))
for (u in units) {
  out <- file.path(O, paste0(u, "_weights.tsv"))
  if (file.exists(out)) next
  sp <- read.delim(file.path(D, paste0(u, "_spots.tsv")))
  C <- as(readMM(file.path(D, paste0(u, ".mtx"))), "CsparseMatrix"); dimnames(C) <- list(genes, sp$spot)
  xy <- data.frame(x = sp$x, y = sp$y, row.names = sp$spot)
  if (anyNA(xy$x)) { xy$x <- seq_len(nrow(xy)); xy$y <- 0 }   # GSE197023 matrices carry no coordinates
  puck <- SpatialRNA(xy, C, setNames(sp$total, sp$spot))
  t0 <- Sys.time()
  rctd <- tryCatch(create.RCTD(puck, ref, max_cores = cores, UMI_min = 100), error = function(e) { message(u, ": ", conditionMessage(e)); NULL })
  if (is.null(rctd)) next
  rctd <- run.RCTD(rctd, doublet_mode = "full")
  w <- as.matrix(normalize_weights(rctd@results$weights))
  write.table(data.frame(spot = rownames(w), w, check.names = FALSE), paste0(out, ".tmp"), sep = "\t", quote = FALSE, row.names = FALSE)
  file.rename(paste0(out, ".tmp"), out)   # atomic: an interrupted run never leaves a partial result
  message(sprintf("%s: %d spots, %.1f min", u, nrow(w), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(rctd, puck, C); invisible(gc())
}
message("RCTD done: ", length(list.files(O, pattern = "_weights\\.tsv$")), " sections")

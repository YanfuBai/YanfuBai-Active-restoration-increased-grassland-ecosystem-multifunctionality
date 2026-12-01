# =============================================================================
# 11_check.R   Compare the tables just written to out/ with out_reference/,
# the tables from the checked run of 19 November 2026.
#
# Most tables must agree exactly. The tables that involve microbial rarefaction
# (random subsampling of reads) can differ slightly between computers with
# different package versions, so they are allowed a small tolerance. The sign
# of a PCoA axis is arbitrary, so axis scores are compared as absolute values.
# The last line printed says whether everything matched.
# =============================================================================
ref_files <- list.files("out_reference", pattern = "\\.csv$")
if (length(ref_files) != 26) stop("out_reference/ should hold 26 CSV files and holds ", length(ref_files), ". Unzip the package again into a new folder.")
loose <- c("TableS4_composition_permanova.csv", "TableS3_composition_contrasts.csv", "TableS9_function_permanova.csv", "TableS2_site_pooled_diversity.csv",
           "site_gamma.csv", "comp_bacteria_sites.csv", "comp_fungi_sites.csv", "comp_pcoa_axes.csv")
bad <- character(0)
for (f in ref_files) {
  if (!file.exists(file.path("out", f))) { cat(sprintf("%-34s MISSING from out/\n", f)); bad <- c(bad, f); next }
  a <- read.csv(file.path("out", f)); b <- read.csv(file.path("out_reference", f))
  if (!identical(dim(a), dim(b)) || !identical(names(a), names(b))) { cat(sprintf("%-34s DIFFERENT shape or column names\n", f)); bad <- c(bad, f); next }
  worst <- 0; text_diff <- 0
  for (v in names(a)) {
    x <- a[[v]]; y <- b[[v]]
    if (is.numeric(x) && is.numeric(y)) {
      if (!identical(is.na(x), is.na(y))) { worst <- Inf; next }
      if (grepl("^pc[0-9]+$", v)) { x <- abs(x); y <- abs(y) }
      d <- abs(x - y); rel <- d / pmax(abs(y), 1e-12)
      worst <- max(worst, pmin(d, rel), na.rm = TRUE)          # a value passes on absolute or on relative difference
    } else text_diff <- text_diff + sum(as.character(x) != as.character(y), na.rm = TRUE) + sum(is.na(x) != is.na(y))
  }
  tol <- if (f %in% loose) 0.03 else 1e-6
  ok <- worst <= tol && text_diff == 0
  cat(sprintf("%-34s %s (largest difference %.2g%s)\n", f, if (ok) (if (worst <= 1e-6) "identical" else "within rarefaction tolerance") else "DIFFERENT",
              worst, if (text_diff) paste0(", ", text_diff, " text cells differ") else ""))
  if (!ok) bad <- c(bad, f)
}
extra <- setdiff(list.files("out", pattern = "\\.csv$"), ref_files)
if (length(extra)) cat("files in out/ with no reference:", paste(extra, collapse = ", "), "\n")
figs <- c("Fig1_overview", "Fig2_composition", "Fig3_function_space", "FigS1_diversity", "FigS2_site_richness", "FigS3_similarity",
          "FigS4_dispersion", "FigS5_functions", "FigS6_multifunctionality_components", "FigS7_age", "FigS8_depth")
nofig <- figs[!file.exists(file.path("out", paste0(figs, ".png"))) | !file.exists(file.path("out", paste0(figs, ".pdf")))]
if (length(nofig)) { cat("figures not written:", paste(nofig, collapse = ", "), "\n"); bad <- c(bad, nofig) }
cat(if (length(bad)) paste0("\nCHECK FAILED for: ", paste(bad, collapse = ", "), "\nDo not use these outputs. Send the console output to JC.\n")
    else "\nCHECK PASSED: all 26 files of numbers (17 tables, 9 working files) match the reference run and all 11 figures were written.\n")

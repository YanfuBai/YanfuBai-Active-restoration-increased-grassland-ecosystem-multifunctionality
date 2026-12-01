# Run the whole analysis from the package root:  source("R/run_all.R")
# The scripts run in the order of their numbers. Each one reads what the earlier ones wrote to out/.
if (!file.exists("R/00_setup.R") || !dir.exists("data"))
  stop("Set the working directory to the package root, the folder that contains R/, data/ and out_reference/.")
# Start from an empty out/ folder, so that no file from an earlier run can be mistaken for a result of this one.
dir.create("out", showWarnings = FALSE)
old <- list.files("out", full.names = TRUE)
if (length(old)) { file.remove(old); cat("removed", length(old), "files left in out/ by an earlier run\n") }
for (s in c("R/01_prepare.R", "R/02_primary.R", "R/03_age.R", "R/04_composition.R", "R/05_gamma.R", "R/06_supplement.R",
            "R/07_extra.R", "R/08_tables.R", "R/09_function_space.R", "R/10_figures.R", "R/11_check.R")) {
  cat("\n======", s, "======\n"); source(s)
}

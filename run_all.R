# run_all.R -------------------------------------------------------------------
# Reproduces the whole re-analysis from the recovered CSVs.
# Base R only; no packages required.
#
#   source("run_all.R")

stopifnot(dir.exists("data"), file.exists("data/fig15_viability.csv"))

cat("R version:", R.version.string, "\n")
for (step in c("R/01_dose_response.R", "R/02_selectivity.R", "R/03_figure.R")) {
  cat("\n", strrep("-", 70), "\n", step, "\n", sep = "")
  source(step, local = new.env())
  graphics.off()
}

dir.create("results", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("\nDone. See results/ and figures/.\n")

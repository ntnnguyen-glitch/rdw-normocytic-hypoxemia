# Full pipeline: extraction, additional variables, analysis, figures and tables.
# Usage:
#   Rscript run_all.R MIMIC_ROOT EICU_ROOT PRIVATE_DIR OUTPUT_DIR
# MIMIC_ROOT holds the hosp/ and icu/ folders of MIMIC-IV v3.1 (original .csv.gz files, including icu/outputevents).
# EICU_ROOT holds the .csv.gz tables of eICU-CRD v2.0.
# PRIVATE_DIR receives patient-level extracts; keep it outside any shared or synced folder.
# OUTPUT_DIR receives aggregate results, figures and tables only.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage: Rscript run_all.R MIMIC_ROOT EICU_ROOT PRIVATE_DIR OUTPUT_DIR")
mimic_root <- args[1]; eicu_root <- args[2]; private_dir <- args[3]; out_dir <- args[4]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
step <- function(script, ...) {
  status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(here, "R", script)), vapply(c(...), shQuote, "")))
  if (status != 0) stop(script, " failed")
}
dir.create(private_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
results <- file.path(out_dir, "results")
step("01_extract.R", "mimic", mimic_root, private_dir)
step("01_extract.R", "eicu", eicu_root, private_dir)
step("02_extract_additional.R", "mimic", mimic_root, private_dir)
step("02_extract_additional.R", "eicu", eicu_root, private_dir)
step("03_analysis.R", private_dir, results)
step("04_figures.R", results, file.path(out_dir, "figures"))
step("05_tables.R", results, file.path(out_dir, "tables"))
message("Done. Aggregate outputs are in ", out_dir)

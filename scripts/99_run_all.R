# ============================================================
# 99_run_all.R
# Run the complete RNA-seq analysis and render the HTML report.
# Open rna-seq-exploratory-analysis.Rproj before running.
# Execute from the project root directory.
# ============================================================

if (!file.exists("rna-seq-exploratory-analysis.Rproj") ||
    !dir.exists("scripts")) {
  stop(
    "Open rna-seq-exploratory-analysis.Rproj in RStudio, ",
    "then run source('scripts/99_run_all.R') from the project root."
  )
}

cat("\n============================================\n")
cat("STARTING COMPLETE RNA-seq WORKFLOW\n")
cat("============================================\n")

cat("\n[1/5] Installing and checking packages...\n")
source("scripts/00_setup.R")

cat("\n[2/5] Loading and validating the airway dataset...\n")
source("scripts/01_load_data.R")

cat("\n[3/5] Running exploratory analysis...\n")
source("scripts/02_exploratory_analysis.R")

cat("\n[4/5] Running differential expression and GO enrichment...\n")
source("scripts/03_differential_expression_enrichment.R")

cat("\n[5/5] Rendering the HTML research report...\n")
rmarkdown::render(
  input = "RNAseq_Project_Report.Rmd",
  output_file = "RNAseq_Project_Report.html",
  output_dir = ".",
  envir = new.env(parent = globalenv()),
  quiet = FALSE
)

cat("\n============================================\n")
cat("COMPLETE RNA-seq WORKFLOW FINISHED\n")
cat("Review results/figures/, results/tables/, and RNAseq_Project_Report.html.\n")
cat("============================================\n")

# ============================================================
# 01_load_data.R
# Load the Bioconductor airway RNA-seq dataset and inspect it.
# Run after 00_setup.R, from the project root directory.
# ============================================================

# 1. Check and load required packages.
required_packages <- c("airway", "SummarizedExperiment")

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Run scripts/00_setup.R first. Missing packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

library(airway)
library(SummarizedExperiment)

# 2. Load the airway dataset.
data("airway", package = "airway")
se <- airway

# 3. Extract raw counts and sample metadata.
counts_matrix <- assay(se)
sample_info <- as.data.frame(colData(se))

# 4. Validate the dataset structure.
if (ncol(counts_matrix) != 8L) {
  stop("Expected 8 samples in the airway dataset.")
}

if (!all(c("cell", "dex") %in% colnames(sample_info))) {
  stop("The sample metadata must contain 'cell' and 'dex' columns.")
}

if (anyNA(counts_matrix)) {
  stop("The raw count matrix contains missing values.")
}

if (any(counts_matrix < 0)) {
  stop("The raw count matrix contains negative values.")
}

# Confirm that each cell line has one treated and one untreated sample.
cell_treatment_table <- with(sample_info, table(cell, dex))

if (!all(cell_treatment_table == 1L)) {
  stop(
    "The expected paired design (one treated and one untreated ",
    "sample per cell line) was not found."
  )
}

# 5. Report dataset dimensions and group structure.
cat("\n====================================\n")
cat("AIRWAY DATASET OVERVIEW\n")
cat("====================================\n")
cat("Number of genes:", nrow(counts_matrix), "\n")
cat("Number of samples:", ncol(counts_matrix), "\n\n")

cat("Treatment groups:\n")
print(table(sample_info$dex))

cat("\nCell lines:\n")
print(table(sample_info$cell))

cat("\nCell line by treatment:\n")
print(cell_treatment_table)

# 6. Save sample metadata in the standard results location.
dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  sample_info,
  "results/tables/sample_metadata.csv",
  row.names = TRUE
)

cat("\nSample metadata saved to results/tables/sample_metadata.csv\n")
cat("Data loading and validation completed successfully.\n")

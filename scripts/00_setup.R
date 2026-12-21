# ============================================================
# 00_setup.R
# RNA-seq project: package installation and environment check
# Run this script first, from the project root directory.
# ============================================================

# 1. Confirm that the project root is the working directory.
if (!file.exists("rna-seq-exploratory-analysis.Rproj") ||
    !dir.exists("scripts")) {
  stop(
    "Open rna-seq-exploratory-analysis.Rproj in RStudio, ",
    "then run this script from the project root."
  )
}

# 2. Set the CRAN repository.
options(repos = c(CRAN = "https://cloud.r-project.org"))

# 3. Install BiocManager if it is not available.
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# 4. Define required CRAN packages.
cran_packages <- c(
  "ggplot2",
  "ggrepel",
  "pheatmap",
  "knitr",
  "rmarkdown"
)

# 5. Install missing CRAN packages only.
missing_cran <- cran_packages[
  !vapply(
    cran_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_cran) > 0) {
  install.packages(missing_cran)
}

# 6. Define required Bioconductor packages.
bioc_packages <- c(
  "airway",
  "SummarizedExperiment",
  "DESeq2",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "enrichplot"
)

# 7. Install missing Bioconductor packages only.
missing_bioc <- bioc_packages[
  !vapply(
    bioc_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_bioc) > 0) {
  BiocManager::install(
    missing_bioc,
    ask = FALSE,
    update = FALSE
  )
}

# 8. Verify all required packages.
all_packages <- c(cran_packages, bioc_packages)

package_status <- vapply(
  all_packages,
  requireNamespace,
  logical(1),
  quietly = TRUE
)

cat("\n====================================\n")
cat("RNA-seq PROJECT: PACKAGE CHECK\n")
cat("====================================\n\n")
print(package_status)

if (!all(package_status)) {
  missing_packages <- names(package_status)[!package_status]
  stop(
    "The following packages are still missing: ",
    paste(missing_packages, collapse = ", "),
    ". Review the installation messages and run the setup script again."
  )
}

# 9. Create the results directory for reproducibility information.
dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

# 10. Record the software environment.
session_file <- "results/tables/session_info.txt"

session_lines <- capture.output({
  cat("RNA-seq project software environment\n")
  cat("=====================================\n\n")
  cat("R version:\n")
  print(R.version.string)
  cat("\nBioconductor version:\n")
  print(BiocManager::version())
  cat("\nSession information:\n")
  print(sessionInfo())
})

writeLines(session_lines, session_file)

cat("\nAll required packages are available.\n")
cat("R and package information saved to: ", session_file, "\n", sep = "")
cat("\n====================================\n")
cat("SETUP COMPLETED SUCCESSFULLY\n")
cat("====================================\n")

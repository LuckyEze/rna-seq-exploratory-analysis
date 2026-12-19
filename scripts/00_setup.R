
# ============================================================
# 00_setup.R
# RNA-seq Project: Package Setup and Verification
# ============================================================

# 1. Set CRAN repository
options(repos = c(CRAN = "https://cloud.r-project.org"))

# 2. Install BiocManager if it is not available
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# 3. Define required CRAN packages
cran_packages <- c(
  "ggplot2",
  "ggrepel",
  "pheatmap"
)

# 4. Install missing CRAN packages only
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

# 5. Define required Bioconductor packages
bioc_packages <- c(
  "airway",
  "SummarizedExperiment",
  "DESeq2",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "enrichplot"
)

# 6. Install missing Bioconductor packages only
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

# 7. Check availability of all required packages
all_packages <- c(
  cran_packages,
  bioc_packages
)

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

# 8. Stop if any required package is missing
if (!all(package_status)) {
  stop(
    "Some required packages are missing. ",
    "Check the installation messages above."
  )
}

cat("\nAll required packages are available.\n")

# 9. Display R and package environment information
cat("\n====================================\n")
cat("R SESSION INFORMATION\n")
cat("====================================\n\n")

cat("R version:\n")
print(R.version.string)

cat("\nBioconductor version:\n")
print(BiocManager::version())

cat("\nLoaded session information:\n")
sessionInfo()

# 10. Completion message
cat("\n====================================\n")
cat("SETUP COMPLETED SUCCESSFULLY\n")
cat("====================================\n")
file.edit("scripts/03_differential_expression_enrichment.R")


grep(
  "top_10_highly_expressed_genes",
  c(
    readLines("README.md"),
    readLines("RNAseq_Project_Report.Rmd")
  ),
  value = TRUE
)

top_genes <- read.csv(
  "results/tables/top_10_highly_expressed_genes.csv"
)

print(head(top_genes))
print(names(top_genes))


dim(top_genes)

head(top_genes[, 1:5])

head(rownames(top_genes))


class(top_genes)
length(top_genes)
str(top_genes, max.level = 1)

grep(
  "top_10_highly_expressed_genes",
  readLines("scripts/03_differential_expression_enrichment.R"),
  value = TRUE
)

grep(
  "top_10_highly_expressed_genes",
  readLines("scripts/02_exploratory_analysis.R"),
  value = TRUE
)
for (f in list.files("scripts", pattern = "\\.R$", full.names = TRUE)) {
  cat("\nChecking:", f, "\n")
  print(grep(
    "top_10_highly_expressed_genes",
    readLines(f, warn = FALSE),
    value = TRUE
  ))
}


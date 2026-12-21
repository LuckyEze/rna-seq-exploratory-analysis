# ============================================================
# 02_exploratory_analysis.R
# Exploratory RNA-seq analysis of airway smooth muscle cells.
# Run after 00_setup.R and 01_load_data.R.
# ============================================================

# 1. Check and load required packages.
required_packages <- c(
  "airway",
  "SummarizedExperiment",
  "DESeq2",
  "ggplot2"
)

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
library(DESeq2)
library(ggplot2)

# 2. Load the dataset and create the DESeq2 object.
data("airway", package = "airway")
se <- airway

dds <- DESeqDataSet(
  se,
  design = ~ cell + dex
)

# 3. Apply the same low-count filter used in the DE analysis.
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]

cat("Genes retained after filtering:", nrow(dds), "\n")
cat("Number of samples:", ncol(dds), "\n")

# 4. Apply VST for exploratory visualisation.
# blind = TRUE makes this transformation independent of the design.
vsd <- vst(dds, blind = TRUE)
vst_counts <- assay(vsd)

# 5. Create the figures directory.
dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

# 6. Save the VST expression distribution plot.
sample_treatment <- as.character(colData(dds)$dex)
sample_colours <- ifelse(
  sample_treatment == "trt",
  "#E76F51",
  "#277DA1"
)

png(
  "results/figures/VST_boxplot.png",
  width = 2400,
  height = 1800,
  res = 300
)

par(mar = c(7, 5, 4, 2))

boxplot(
  vst_counts,
  las = 2,
  outline = FALSE,
  col = sample_colours,
  main = "Gene Expression Distribution After VST",
  xlab = "Biological Samples",
  ylab = "Variance-Stabilised Expression"
)

legend(
  "topright",
  legend = c("Dexamethasone-treated", "Untreated"),
  fill = c("#E76F51", "#277DA1"),
  border = NA,
  bty = "n",
  cex = 0.85
)

dev.off()

# 7. Perform PCA using the variance-stabilised counts.
pca_data <- plotPCA(
  vsd,
  intgroup = c("dex", "cell"),
  returnData = TRUE
)

percent_var_raw <- 100 * attr(pca_data, "percentVar")
percent_var <- round(percent_var_raw)

# Save exact PCA variance values for the reproducible report.
dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

pca_variance <- data.frame(
  principal_component = c("PC1", "PC2"),
  percent_variance = round(percent_var_raw[1:2], 2)
)

write.csv(
  pca_variance,
  "results/tables/PCA_variance.csv",
  row.names = FALSE
)

# 8. Create and save the PCA plot.
pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    colour = dex,
    shape = cell
  )
) +
  geom_point(size = 4) +
  scale_colour_manual(
    values = c(
      trt = "#E76F51",
      untrt = "#277DA1"
    ),
    labels = c(
      trt = "Dexamethasone-treated",
      untrt = "Untreated"
    )
  ) +
  labs(
    title = "PCA of Airway Smooth Muscle RNA-seq Samples",
    x = paste0("PC1: ", percent_var[1], "% variance"),
    y = paste0("PC2: ", percent_var[2], "% variance"),
    colour = "Treatment",
    shape = "Cell line"
  ) +
  theme_minimal(base_size = 12)

print(pca_plot)

ggsave(
  "results/figures/PCA_plot.png",
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)

cat("\nPCA variance explained:\n")
cat("PC1:", percent_var[1], "%\n")
cat("PC2:", percent_var[2], "%\n")
cat("\nExploratory analysis completed successfully.\n")
cat("Figures saved in results/figures/\n")

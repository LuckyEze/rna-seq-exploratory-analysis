
# ============================================================
# 02_exploratory_analysis.R
# Exploratory RNA-seq analysis of airway smooth muscle cells
# ============================================================

# 1. Load required packages
library(airway)
library(SummarizedExperiment)
library(DESeq2)
library(ggplot2)

# 2. Load the airway dataset
data("airway", package = "airway")

# Restore the experiment object
se <- airway

# 3. Create a DESeq2 dataset
# Account for differences between cell lines and treatment
dds <- DESeqDataSet(
  se,
  design = ~ cell + dex
)

# 4. Remove genes with very low read counts
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]

cat("Genes retained after filtering:", nrow(dds), "\n")
cat("Number of samples:", ncol(dds), "\n")

# 5. Apply variance-stabilising transformation
# This transformation is for exploratory visualisation.
vsd <- vst(dds, blind = TRUE)

# Extract transformed expression values
vst_counts <- assay(vsd)

# 6. Create the figures folder if it does not exist
dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

# 7. Plot and save the VST expression boxplot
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
  col = "darkorange",
  main = "Gene Expression Distribution After VST",
  xlab = "Biological Samples",
  ylab = "Variance-Stabilised Expression"
)

dev.off()

# 8. Perform principal component analysis
pca_data <- plotPCA(
  vsd,
  intgroup = c("dex", "cell"),
  returnData = TRUE
)

# Calculate the percentage of variance explained
percent_var <- round(
  100 * attr(pca_data, "percentVar")
)

# 9. Create the PCA plot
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
  labs(
    title = "PCA of Airway Smooth Muscle RNA-seq Samples",
    x = paste0("PC1: ", percent_var[1], "% variance"),
    y = paste0("PC2: ", percent_var[2], "% variance"),
    colour = "Treatment",
    shape = "Cell line"
  ) +
  theme_minimal(base_size = 12)

print(pca_plot)

# 10. Save the PCA plot
ggsave(
  "results/figures/PCA_plot.png",
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# 11. Confirm completion
cat("\nExploratory analysis completed successfully.\n")
cat("Figures saved in results/figures/\n")

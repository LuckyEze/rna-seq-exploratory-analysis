
# ==========================================
# 01. Load RNA-seq Dataset
# Dataset: airway
# ==========================================

# Load required packages
library(airway)
library(SummarizedExperiment)

# Load the airway dataset
data("airway")

# Assign the dataset
se <- airway

# Extract raw gene counts
counts_matrix <- assay(se)

# Extract sample information
sample_info <- as.data.frame(colData(se))

# Inspect dataset dimensions
cat("Number of genes:", nrow(counts_matrix), "\n")
cat("Number of samples:", ncol(counts_matrix), "\n")

# Inspect sample information
print(sample_info)

# Inspect the first few rows of the count matrix
head(counts_matrix)

# Confirm treatment groups
table(sample_info$dex)

# Confirm cell lines
table(sample_info$cell)


# Create data directory if it does not exist
if (!dir.exists("data")) {
  dir.create("data")
}

# Save sample metadata
write.csv(
  sample_info,
  "data/sample_metadata.csv",
  row.names = TRUE
)

cat("Sample metadata saved successfully.\n")

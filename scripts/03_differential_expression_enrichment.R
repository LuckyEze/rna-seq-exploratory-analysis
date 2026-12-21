
# ============================================================
# 03_differential_expression_enrichment.R
# Differential expression and functional enrichment analysis
# Dexamethasone-treated vs untreated airway smooth muscle cells
# Dataset: airway (GSE52778)
# ============================================================


# 1. Check and load required packages

required_packages <- c(
  "airway",
  "SummarizedExperiment",
  "DESeq2",
  "ggplot2",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "enrichplot",
  "pheatmap",
  "ggrepel"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      paste(
        "Missing package:", pkg,
        "- install it before running this script."
      )
    )
  }
}

library(airway)
library(SummarizedExperiment)
library(DESeq2)
library(ggplot2)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)
library(enrichplot)
library(pheatmap)
library(ggrepel)


# 2. Create output directories

dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)


# 3. Load the airway dataset

data("airway", package = "airway")

se <- airway

counts_matrix <- assay(se)

sample_info <- as.data.frame(colData(se))

write.csv(
  sample_info,
  "results/tables/sample_metadata.csv",
  row.names = TRUE
)

cat("Number of genes:", nrow(counts_matrix), "\n")
cat("Number of samples:", ncol(counts_matrix), "\n")


# 4. Create the DESeq2 dataset

design <- ~ cell + dex

dds <- DESeqDataSet(
  se,
  design = design
)


# 5. Filter genes with very low counts

keep <- rowSums(counts(dds) >= 10) >= 2

dds <- dds[keep, ]

cat("Genes after filtering:", nrow(dds), "\n")


# 6. Run differential expression analysis

dds <- DESeq(dds)

cat("\nAvailable model coefficients:\n")
print(resultsNames(dds))

if (!"dex_untrt_vs_trt" %in% resultsNames(dds)) {
  stop("Expected treatment coefficient was not found.")
}

# Contrast: untreated versus dexamethasone-treated
res <- results(
  dds,
  name = "dex_untrt_vs_trt",
  alpha = 0.05
)

res_df <- as.data.frame(res)

res_df$gene_id <- rownames(res_df)

# Save all differential expression results
write.csv(
  res_df,
  "results/tables/all_differential_expression_results.csv",
  row.names = FALSE
)


# 7. Identify significant genes

sig_genes <- subset(
  res_df,
  !is.na(padj) & padj < 0.05
)

# Annotate Ensembl IDs with gene symbols
all_symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = sig_genes$gene_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

sig_genes$gene_symbol <- unname(
  all_symbols[sig_genes$gene_id]
)

write.csv(
  sig_genes,
  "results/tables/significant_genes_annotated.csv",
  row.names = FALSE
)

# Separate genes by direction of expression
# Negative log2FC = higher in treated samples
# Positive log2FC = higher in untreated samples

treated_genes <- subset(
  sig_genes,
  log2FoldChange < 0
)

untreated_genes <- subset(
  sig_genes,
  log2FoldChange > 0
)

cat("\nDifferential expression results:\n")
cat("Significant genes:", nrow(sig_genes), "\n")
cat("Higher in treated:", nrow(treated_genes), "\n")
cat("Higher in untreated:", nrow(untreated_genes), "\n")


# 8. Map Ensembl IDs to Entrez IDs for GO analysis
#
# One consistent mapping is generated from all genes tested by DESeq2.
# Ambiguous mappings are excluded in both directions:
# - one Ensembl ID associated with multiple Entrez IDs;
# - one Entrez ID associated with multiple Ensembl IDs.
#
# This produces a one-to-one mapping table for the treated set,
# untreated set, and background universe.

background_gene_ids <- unique(rownames(dds))

direct_mapping <- suppressWarnings(
  bitr(
    background_gene_ids,
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
)

direct_mapping <- unique(
  direct_mapping[
    !is.na(direct_mapping$ENSEMBL) &
      !is.na(direct_mapping$ENTREZID) &
      direct_mapping$ENSEMBL != "" &
      direct_mapping$ENTREZID != "",
    c("ENSEMBL", "ENTREZID"),
    drop = FALSE
  ]
)

if (nrow(direct_mapping) == 0) {
  stop("No Ensembl-to-Entrez mappings were returned.")
}

# Identify Ensembl IDs with more than one Entrez assignment.
ensembl_mapping_counts <- table(direct_mapping$ENSEMBL)

ambiguous_ensembl <- names(
  ensembl_mapping_counts[ensembl_mapping_counts > 1]
)

# Identify Entrez IDs linked to more than one Ensembl ID.
entrez_mapping_counts <- table(direct_mapping$ENTREZID)

ambiguous_entrez <- names(
  entrez_mapping_counts[entrez_mapping_counts > 1]
)

# Retain only unambiguous one-to-one mapping relationships.
clean_mapping <- direct_mapping[
  !direct_mapping$ENSEMBL %in% ambiguous_ensembl &
    !direct_mapping$ENTREZID %in% ambiguous_entrez,
  ,
  drop = FALSE
]

clean_mapping <- unique(clean_mapping)

if (anyDuplicated(clean_mapping$ENSEMBL) > 0 ||
    anyDuplicated(clean_mapping$ENTREZID) > 0) {
  stop("The cleaned Ensembl-to-Entrez mapping is not one-to-one.")
}

if (nrow(clean_mapping) == 0) {
  stop("No unambiguous Ensembl-to-Entrez mappings remain.")
}

# Save the exact mapping table used for enrichment.
write.csv(
  clean_mapping,
  "results/tables/clean_ensembl_entrez_mapping.csv",
  row.names = FALSE
)

# Calculate mapping coverage for each enrichment gene set.
summarise_mapping <- function(gene_ids, group_name) {

  gene_ids <- unique(as.character(gene_ids))

  matched_rows <- clean_mapping[
    clean_mapping$ENSEMBL %in% gene_ids,
    ,
    drop = FALSE
  ]

  mapped_ensembl <- unique(matched_rows$ENSEMBL)
  unique_entrez <- unique(matched_rows$ENTREZID)

  data.frame(
    Gene_set = group_name,
    Input_Ensembl = length(gene_ids),
    Mapped_Ensembl = length(mapped_ensembl),
    Unmapped_or_ambiguous = length(gene_ids) -
      length(mapped_ensembl),
    Mapping_percent = round(
      100 * length(mapped_ensembl) / length(gene_ids),
      2
    ),
    Unique_Entrez = length(unique_entrez)
  )
}

mapping_summary <- rbind(
  summarise_mapping(
    treated_genes$gene_id,
    "Higher in treated"
  ),
  summarise_mapping(
    untreated_genes$gene_id,
    "Higher in untreated"
  ),
  summarise_mapping(
    background_gene_ids,
    "Background"
  )
)

write.csv(
  mapping_summary,
  "results/tables/GO_mapping_summary.csv",
  row.names = FALSE
)

# Extract unique Entrez IDs using the same cleaned mapping table.
treated_ids <- unique(
  clean_mapping$ENTREZID[
    clean_mapping$ENSEMBL %in% treated_genes$gene_id
  ]
)

untreated_ids <- unique(
  clean_mapping$ENTREZID[
    clean_mapping$ENSEMBL %in% untreated_genes$gene_id
  ]
)

background_ids <- unique(clean_mapping$ENTREZID)

if (length(treated_ids) == 0 ||
    length(untreated_ids) == 0 ||
    length(background_ids) == 0) {
  stop("One or more GO enrichment gene sets are empty after mapping.")
}

if (length(intersect(treated_ids, untreated_ids)) > 0) {
  stop("Treated and untreated Entrez gene sets unexpectedly overlap.")
}

if (!all(c(treated_ids, untreated_ids) %in% background_ids)) {
  stop("A test gene is missing from the mapped background universe.")
}

cat("\nEnsembl-to-Entrez mapping summary:\n")
print(mapping_summary)

cat("\nAmbiguous Ensembl IDs excluded:", length(ambiguous_ensembl), "\n")
cat("Entrez IDs shared by multiple Ensembl IDs excluded:",
    length(ambiguous_entrez), "\n")
cat("Unique treated Entrez IDs:", length(treated_ids), "\n")
cat("Unique untreated Entrez IDs:", length(untreated_ids), "\n")
cat("Unique background Entrez IDs:", length(background_ids), "\n")


# 9. GO Biological Process enrichment

ego_treated <- enrichGO(
  gene = treated_ids,
  universe = background_ids,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

ego_untreated <- enrichGO(
  gene = untreated_ids,
  universe = background_ids,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

# Convert enrichment results to data frames
treated_results <- as.data.frame(ego_treated)
untreated_results <- as.data.frame(ego_untreated)

# Sort by adjusted p-value
treated_results <- treated_results[
  order(treated_results$p.adjust),
]

untreated_results <- untreated_results[
  order(untreated_results$p.adjust),
]

# Save enrichment tables
write.csv(
  treated_results,
  "results/tables/GO_treated.csv",
  row.names = FALSE
)

write.csv(
  untreated_results,
  "results/tables/GO_untreated.csv",
  row.names = FALSE
)

cat("\nGO enrichment results:\n")
cat("Treated enriched terms:", nrow(treated_results), "\n")
cat("Untreated enriched terms:", nrow(untreated_results), "\n")


# 10. GO enrichment dotplots

p_treated <- dotplot(
  ego_treated,
  showCategory = 15,
  title = "GO Biological Processes: Higher Expression in Treated Cells"
)

ggsave(
  "results/figures/GO_treated.png",
  plot = p_treated,
  width = 10,
  height = 8,
  dpi = 300
)

p_untreated <- dotplot(
  ego_untreated,
  showCategory = 15,
  title = "GO Biological Processes: Higher Expression in Untreated Cells"
)

ggsave(
  "results/figures/GO_untreated.png",
  plot = p_untreated,
  width = 10,
  height = 8,
  dpi = 300
)


# 11. Selected gene analysis

key_genes <- c(
  "ACTA2", "ROCK1", "ROCK2",
  "MYL9", "MYL6", "CFL1",
  "FLNA", "VASP", "RAC1",
  "ITGB1", "VCL", "TLN1",
  "ATP2A2", "EDNRB"
)

key_gene_stats <- res_df

key_symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = key_gene_stats$gene_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

key_gene_stats$gene_symbol <- unname(
  key_symbols[key_gene_stats$gene_id]
)

key_gene_stats <- key_gene_stats[
  key_gene_stats$gene_symbol %in% key_genes,
]

# Calculate approximate 95% confidence intervals
key_gene_stats$lower_CI <- (
  key_gene_stats$log2FoldChange -
    1.96 * key_gene_stats$lfcSE
)

key_gene_stats$upper_CI <- (
  key_gene_stats$log2FoldChange +
    1.96 * key_gene_stats$lfcSE
)

# Convert to treated/untreated expression ratios
key_gene_stats$treated_vs_untreated <- (
  2^(-key_gene_stats$log2FoldChange)
)

key_gene_stats$lower_ratio <- (
  2^(-key_gene_stats$upper_CI)
)

key_gene_stats$upper_ratio <- (
  2^(-key_gene_stats$lower_CI)
)

key_gene_stats <- key_gene_stats[
  order(key_gene_stats$padj),
]

write.csv(
  key_gene_stats,
  "results/tables/key_gene_results.csv",
  row.names = FALSE
)

cat("\nSelected genes identified:", nrow(key_gene_stats), "\n")


# 12. Check selected glucocorticoid-responsive genes

known_genes <- c(
  "DUSP1",
  "KLF15",
  "PER1",
  "TSC22D3",
  "CRISPLD2"
)

known_gene_results <- res_df

known_symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = known_gene_results$gene_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

known_gene_results$gene_symbol <- unname(
  known_symbols[known_gene_results$gene_id]
)

known_gene_results <- known_gene_results[
  known_gene_results$gene_symbol %in% known_genes,
  c(
    "gene_symbol",
    "log2FoldChange",
    "pvalue",
    "padj"
  )
]

write.csv(
  known_gene_results,
  "results/tables/glucocorticoid_responsive_genes.csv",
  row.names = FALSE
)


# 13. Create transformed expression values for the heatmap

# VST is used for visualisation, not differential testing.
vsd <- vst(dds, blind = FALSE)

vst_counts <- assay(vsd)

selected_ids <- key_gene_stats$gene_id

heatmap_data <- vst_counts[
  selected_ids,
  ,
  drop = FALSE
]

# Replace Ensembl IDs with gene symbols
heatmap_symbols <- key_gene_stats$gene_symbol[
  match(rownames(heatmap_data), key_gene_stats$gene_id)
]

rownames(heatmap_data) <- make.unique(heatmap_symbols)

# Calculate row-wise Z-scores
heatmap_scaled <- t(scale(t(heatmap_data)))

# Prepare sample annotations
annotation_col <- as.data.frame(
  colData(se)[, c("dex", "cell")]
)

annotation_col <- annotation_col[
  colnames(heatmap_scaled),
  ,
  drop = FALSE
]

# Generate and save annotated heatmap
pheatmap(
  heatmap_scaled,
  annotation_col = annotation_col,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  border_color = NA,
  main = "Selected Gene Expression Across Treatment Groups",
  filename = "results/figures/key_gene_heatmap_annotated.png",
  width = 11,
  height = 8
)


# 14. Volcano plot

volcano_df <- res_df

# Map symbols for all genes
volcano_symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = volcano_df$gene_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

volcano_df$gene_symbol <- unname(
  volcano_symbols[volcano_df$gene_id]
)

volcano_df <- volcano_df[
  !is.na(volcano_df$padj) &
    !is.na(volcano_df$log2FoldChange),
]

volcano_df$neg_log10_padj <- -log10(
  pmax(volcano_df$padj, .Machine$double.xmin)
)

volcano_df$category <- "Not significant"

volcano_df$category[
  volcano_df$padj < 0.05 &
    volcano_df$log2FoldChange < 0
] <- "Higher in treated"

volcano_df$category[
  volcano_df$padj < 0.05 &
    volcano_df$log2FoldChange > 0
] <- "Higher in untreated"

label_df <- volcano_df[
  volcano_df$gene_symbol %in% known_genes,
]

volcano_plot <- ggplot(
  volcano_df,
  aes(
    x = log2FoldChange,
    y = neg_log10_padj,
    colour = category
  )
) +
  geom_point(alpha = 0.55, size = 1.5) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  geom_point(
    data = label_df,
    aes(
      x = log2FoldChange,
      y = neg_log10_padj
    ),
    inherit.aes = FALSE,
    size = 2.5
  ) +
  geom_text_repel(
    data = label_df,
    aes(
      x = log2FoldChange,
      y = neg_log10_padj,
      label = gene_symbol
    ),
    inherit.aes = FALSE,
    size = 3.5,
    max.overlaps = Inf
  ) +
  scale_colour_manual(
    values = c(
      "Higher in treated" = "#E76F51",
      "Higher in untreated" = "#277DA1",
      "Not significant" = "#B8C0CC"
    )
  ) +
  labs(
    title = "Differential Gene Expression Following Dexamethasone Exposure",
    subtitle = "DESeq2 analysis of human airway smooth muscle cells",
    x = "Log2 fold change (untreated vs dexamethasone-treated)",
    y = "-Log10 adjusted p-value",
    colour = "Expression category"
  ) +
  theme_classic(base_size = 12)

print(volcano_plot)

ggsave(
  "results/figures/volcano_plot.png",
  plot = volcano_plot,
  width = 10,
  height = 7,
  dpi = 300
)


# 15. Final analysis summary

cat("\n========================================\n")
cat("DIFFERENTIAL EXPRESSION ANALYSIS SUMMARY\n")
cat("========================================\n")

cat("Genes retained after filtering:", nrow(dds), "\n")
cat(
  "Significant genes (adjusted p < 0.05):",
  nrow(sig_genes), "\n"
)

cat(
  "Higher in dexamethasone-treated samples:",
  nrow(treated_genes), "\n"
)

cat(
  "Higher in untreated samples:",
  nrow(untreated_genes), "\n"
)

cat(
  "GO terms enriched in treated group:",
  nrow(treated_results), "\n"
)

cat(
  "GO terms enriched in untreated group:",
  nrow(untreated_results), "\n"
)

cat(
  "Selected genes identified:",
  nrow(key_gene_stats), "\n"
)

cat("\nAnalysis completed successfully.\n")
cat("Check results/figures and results/tables.\n")


# Exploratory RNA-seq Analysis of Airway Smooth Muscle Cells

## Project Overview

This project presents an exploratory RNA-sequencing (RNA-seq) analysis of human airway smooth muscle cells exposed to dexamethasone, a synthetic glucocorticoid, compared with untreated controls.

Using R and Bioconductor, the project investigates transcript-level expression patterns, identifies differentially expressed genes, and explores biological processes associated with dexamethasone exposure.

The workflow covers data acquisition, quality-oriented exploratory analysis, differential expression testing, gene annotation, Gene Ontology (GO) enrichment, visualisation, and biological interpretation.

The project was developed as a reproducible computational biology exercise using a publicly available dataset.

## Research Objectives

- Examine gene expression patterns across treated and untreated samples.
- Identify differentially expressed genes following dexamethasone exposure.
- Investigate biological processes enriched among genes with higher estimated expression in each condition.
- Examine selected genes associated with smooth muscle biology and glucocorticoid-responsive transcription.
- Interpret the findings in the context of airway smooth muscle biology.

## Dataset

The analysis uses the `airway` dataset distributed through Bioconductor.

| Characteristic | Description |
|---|---|
| Organism | *Homo sapiens* |
| Cell type | Human airway smooth muscle cells |
| Treatment | Dexamethasone |
| Comparison | Treated versus untreated |
| Total samples | 8 |
| Cell lines | 4 |
| Data source | Bioconductor `airway` package |
| Original study | Himes et al. (2014) |
| GEO accession | [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) |

The dataset is accessed directly through the [Bioconductor airway package](https://bioconductor.org/packages/airway/). Raw count data are not manually duplicated in this repository.

## Tools and Packages

The analysis was conducted using R and Bioconductor.

| Package | Purpose |
|---|---|
| `airway` | Access to the RNA-seq dataset |
| `SummarizedExperiment` | Management of expression data and sample metadata |
| `DESeq2` | Differential expression analysis |
| `ggplot2` | Data visualisation |
| `ggrepel` | Gene labelling in the volcano plot |
| `pheatmap` | Heatmap generation |
| `AnnotationDbi` | Gene identifier annotation |
| `org.Hs.eg.db` | Human gene annotation |
| `clusterProfiler` | GO enrichment analysis |
| `enrichplot` | Enrichment result visualisation |

## Analysis Workflow

The project follows four main stages:

**1. Environment and data preparation**
- Verify and install required packages.
- Load the airway RNA-seq dataset.
- Extract raw gene counts and sample metadata.
- Inspect sample groups and cell-line information.

**2. Exploratory data analysis**
- Filter genes with very low read counts.
- Apply variance-stabilising transformation (VST).
- Examine expression distributions.
- Perform principal component analysis (PCA).

**3. Differential expression and functional enrichment**
- Fit a DESeq2 model.
- Account for cell-line differences using the design formula `~ cell + dex`.
- Identify differentially expressed genes.
- Annotate Ensembl gene identifiers.
- Perform Gene Ontology Biological Process enrichment analysis.

**4. Biological interpretation and visualisation**
- Examine selected smooth muscle and cytoskeleton-associated genes.
- Assess selected glucocorticoid-responsive genes.
- Generate volcano plots, enrichment plots, and annotated heatmaps.
- Export result tables and figures.

### Statistical Model

The differential expression analysis uses the DESeq2 design formula:

`~ cell + dex`

This model accounts for baseline differences between the four cell lines while estimating a common treatment effect.

The treatment coefficient is `dex_untrt_vs_trt`.

Interpretation:

- Negative log2 fold change: higher estimated expression in dexamethasone-treated samples.
- Positive log2 fold change: higher estimated expression in untreated samples.

Differential expression significance was assessed using a Benjamini-Hochberg adjusted p-value threshold of 0.05.

VST was used for exploratory visualisation and heatmap generation, not for differential expression testing. DESeq2 differential expression testing used the original raw count data.

## Key Findings

After filtering, **17,199 genes** were retained for differential expression analysis.

At an adjusted p-value threshold of 0.05:

| Result | Number |
|---|---:|
| Total significant genes | 4,100 |
| Higher estimated expression in treated samples | 2,223 |
| Higher estimated expression in untreated samples | 1,877 |

The analysis identified differentially expressed genes in both treatment groups.

GO Biological Process enrichment identified:
- 351 enriched terms among genes with higher estimated expression in treated samples.
- 211 enriched terms among genes with higher estimated expression in untreated samples.

Selected genes associated with smooth muscle structure, cytoskeletal organisation, and cell adhesion, including `ACTA2`, `ROCK1`, `ROCK2`, `MYL9`, and `VCL`, showed higher estimated expression in dexamethasone-treated samples.

Five selected genes associated with glucocorticoid-responsive transcriptional processes, including `DUSP1`, `KLF15`, `PER1`, `TSC22D3`, and `CRISPLD2`, also showed higher estimated expression in treated samples.

These results describe differences in transcript abundance. They do not independently establish changes in protein abundance, airway smooth muscle contractility, or other functional outcomes.

## Visualisations and Results

Figures generated by the analysis are saved in `results/figures/`.

| Figure | Description |
|---|---|
| `VST_boxplot.png` | Distribution of variance-stabilised expression values across samples |
| `PCA_plot.png` | Principal component analysis of the RNA-seq samples |
| `volcano_plot.png` | Differential expression results and selected gene labels |
| `GO_treated.png` | GO Biological Process enrichment for genes higher in treated samples |
| `GO_untreated.png` | GO Biological Process enrichment for genes higher in untreated samples |
| `key_gene_heatmap_annotated.png` | Expression patterns of selected genes with sample annotations |

Analysis tables are saved in `results/tables/`, including:
- All differential expression results.
- Annotated significant genes.
- GO enrichment results.
- Selected gene results.
- Glucocorticoid-responsive gene results.
- Sample metadata.

## Repository Structure

```text
rna-seq-exploratory-analysis/
│
├── data/
│   └── README.md
│
├── scripts/
│   ├── 00_setup.R
│   ├── 01_load_data.R
│   ├── 02_exploratory_analysis.R
│   └── 03_differential_expression_enrichment.R
│
├── results/
│   ├── figures/
│   └── tables/
│
├── RNAseq_Project_Report.Rmd
├── RNAseq_Project_Report.html
├── README.md
├── .gitignore
└── rna-seq-exploratory-analysis.Rproj
```

## Reproducibility

The project was developed using:

- R 4.6.1
- Bioconductor 3.24
- RStudio

### Running the Analysis

1. Install R and RStudio.
2. Clone or download this repository.
3. Open `rna-seq-exploratory-analysis.Rproj` in RStudio.
4. Run the scripts from the project root directory in the following order:

```r
source("scripts/00_setup.R")

source("scripts/01_load_data.R")

source("scripts/02_exploratory_analysis.R")

source("scripts/03_differential_expression_enrichment.R")
```

The setup script checks for required packages and installs missing dependencies.

The complete analysis report is available as `RNAseq_Project_Report.html`. Its editable source is `RNAseq_Project_Report.Rmd`.

## Limitations

- The dataset contains only eight samples.
- Each of the four cell lines has one treated and one untreated sample.
- The small sample size limits the strength and generalisability of biological conclusions.
- Gene Ontology enrichment depends on annotation coverage. Some Ensembl identifiers could not be mapped to Entrez identifiers.
- Transcript abundance does not directly measure protein abundance or biological function.
- The statistical model estimates a common treatment effect across cell lines and does not test treatment-by-cell-line interactions.
- Enrichment results indicate over-representation of annotated biological processes, not direct evidence of pathway activation.

## References

1. Himes, B. E., et al. (2014). RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLOS ONE*. https://doi.org/10.1371/journal.pone.0099625

2. Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550. https://doi.org/10.1186/s13059-014-0550-8

3. Yu, G., Wang, L. G., Han, Y., & He, Q. Y. (2012). clusterProfiler: An R package for comparing biological themes among gene clusters. *OMICS*, 16(5), 284–287. https://doi.org/10.1089/omi.2011.0118

4. Bioconductor. [airway: RNA-seq data from airway smooth muscle cells](https://bioconductor.org/packages/airway/).

## Author

**Eze Ikechukwu Lucky**

Pharmacognosy | Bioinformatics | Computational Biology

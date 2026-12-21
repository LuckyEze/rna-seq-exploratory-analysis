# Exploratory RNA-seq Analysis of Airway Smooth Muscle Cells

An end-to-end exploratory bulk RNA-seq workflow analysing dexamethasone-treated and untreated human airway smooth muscle cell samples from the Bioconductor `airway` dataset.

The project uses R and Bioconductor to perform data inspection, exploratory visualisation, differential expression testing, gene annotation and Gene Ontology (GO) Biological Process enrichment.

## Research questions

- How do transcript abundance profiles differ between dexamethasone-treated and untreated samples?
- Which genes show statistically significant differences in estimated expression?
- Which GO Biological Process terms are over-represented among genes with higher estimated expression in each condition?
- What do selected smooth-muscle-associated and glucocorticoid-responsive genes show in this dataset?

## Dataset

| Characteristic | Description |
|---|---|
| Organism | *Homo sapiens* |
| Cell type | Human airway smooth muscle cells |
| Treatment | Dexamethasone |
| Samples | 8 total: 4 treated and 4 untreated |
| Cell lines | 4, with one treated and one untreated sample per line |
| Dataset | Bioconductor `airway` |
| GEO accession | [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) |
| Original study | Himes et al. (2014) |

The raw count matrix is loaded directly from the Bioconductor `airway` package. It is not duplicated in this repository.

## Gene identifier mapping for GO analysis

The GO workflow maps the filtered DESeq2 Ensembl gene identifiers directly to Entrez IDs using `org.Hs.eg.db`. Ambiguous relationships are excluded in both directions: Ensembl IDs linked to multiple Entrez IDs and Entrez IDs linked to multiple Ensembl IDs. The resulting one-to-one mapping is used consistently for both treatment-associated gene sets and the mapped background universe. Mapping coverage and the exact retained mappings are saved to `results/tables/GO_mapping_summary.csv` and `results/tables/clean_ensembl_entrez_mapping.csv`.

## Analysis workflow

1. **Environment setup:** install and verify required CRAN and Bioconductor packages; record R and package-session information.
2. **Data loading:** load raw counts and metadata; check the eight-sample paired cell-line structure.
3. **Exploratory analysis:** filter low-count genes, apply a variance-stabilising transformation (VST), inspect expression distributions and perform PCA.
4. **Differential expression:** use DESeq2 with the design formula `~ cell + dex`.
5. **Functional enrichment:** perform GO Biological Process over-representation analysis with clusterProfiler.
6. **Selected-gene review:** examine genes associated with smooth muscle structure, cytoskeletal organisation, calcium handling and glucocorticoid-responsive transcription.

## Statistical approach

The differential expression model is:

```r
design = ~ cell + dex
```

This model accounts for baseline differences between cell lines and estimates a common treatment effect. The contrast used is `dex_untrt_vs_trt` (untreated relative to dexamethasone-treated).

- Negative log2 fold change: higher estimated transcript abundance in dexamethasone-treated samples.
- Positive log2 fold change: higher estimated transcript abundance in untreated samples.
- Differential expression threshold: Benjamini-Hochberg adjusted p-value (FDR) below 0.05.

VST values are used for exploratory visualisation and the selected-gene heatmap. DESeq2 differential expression testing uses the original raw integer counts.

## Key findings

After low-count filtering, 17,199 genes were retained.

| Result | Number |
|---|---:|
| Significant genes (adjusted p-value < 0.05) | 4,100 |
| Higher estimated expression in treated samples | 2,223 |
| Higher estimated expression in untreated samples | 1,877 |
The final GO analysis used a cleaned one-to-one Ensembl-to-Entrez mapping. Ensembl IDs with multiple Entrez assignments and Entrez IDs shared by multiple Ensembl IDs were excluded before enrichment testing. The final mapping coverage was:

| Gene set | Input Ensembl IDs | Mapped Ensembl IDs | Mapping rate | Unique Entrez IDs |
|---|---:|---:|---:|---:|
| Higher in treated | 2,223 | 2,083 | 93.70% | 2,083 |
| Higher in untreated | 1,877 | 1,732 | 92.27% | 1,732 |
| Background | 17,199 | 14,462 | 84.09% | 14,462 |

The corrected GO analysis identified **342 enriched terms** in the treated-associated gene set and **197 enriched terms** in the untreated-associated gene set. The exact mapping and coverage tables are generated as `results/tables/clean_ensembl_entrez_mapping.csv` and `results/tables/GO_mapping_summary.csv`.

Selected genes including `ACTA2`, `ROCK1`, `ROCK2`, `MYL9` and `VCL` showed higher estimated transcript abundance in treated samples. Five examined glucocorticoid-responsive genes (`DUSP1`, `KLF15`, `PER1`, `TSC22D3` and `CRISPLD2`) also had negative log2 fold changes under the untreated-versus-treated contrast.

These are transcript-level associations. They do not establish changes in protein abundance, protein activity, airway smooth-muscle contractility or physiological function. The selected glucocorticoid-responsive genes were examined in the same dataset and therefore do not constitute independent validation.

## Visual results

### Expression distribution after VST

![VST expression distribution](results/figures/VST_boxplot.png)

### Principal component analysis

![PCA of airway RNA-seq samples](results/figures/PCA_plot.png)

### Differential expression

![Volcano plot](results/figures/volcano_plot.png)

### GO Biological Process enrichment

| Higher estimated expression in treated samples | Higher estimated expression in untreated samples |
|---|---|
| ![GO enrichment in treated samples](results/figures/GO_treated.png) | ![GO enrichment in untreated samples](results/figures/GO_untreated.png) |

### Selected-gene expression heatmap

![Selected-gene heatmap](results/figures/key_gene_heatmap_annotated.png)

## Repository structure

```text
rna-seq-exploratory-analysis/
├── data/
│   └── README.md
├── scripts/
│   ├── 00_setup.R
│   ├── 01_load_data.R
│   ├── 02_exploratory_analysis.R
│   ├── 03_differential_expression_enrichment.R
│   └── 99_run_all.R
├── results/
│   ├── figures/
│   └── tables/
├── RNAseq_Project_Report.Rmd
├── RNAseq_Project_Report.html
├── README.md
├── .gitignore
└── rna-seq-exploratory-analysis.Rproj
```

## Reproducing the analysis

The project was developed with R 4.6.1, Bioconductor 3.24, renv 1.3.1 and RStudio on Windows 11. The repository includes an `renv.lock` file that records the package environment.

1. Install R 4.6.1 and RStudio.
2. Clone this repository.
3. Open `rna-seq-exploratory-analysis.Rproj` in RStudio.
4. Restore the recorded package environment from the RStudio Console:

```r
renv::restore()
renv::status()
```

5. From the project root, run the complete workflow:

```r
source("scripts/99_run_all.R")
```

The runner loads the Bioconductor `airway` dataset, validates the sample metadata, performs exploratory analysis, differential expression and GO enrichment, and renders the HTML report. The raw dataset is obtained through the installed `airway` package; a separate raw-data download is not required.

The runner overwrites the project's generated figures, tables and HTML report. For step-by-step execution, run `00_setup.R`, `01_load_data.R`, `02_exploratory_analysis.R`, and `03_differential_expression_enrichment.R` in that order, then render `RNAseq_Project_Report.Rmd`.

The setup script records the local software environment in `results/tables/session_info.txt`. The exploratory analysis saves PCA variance percentages to `results/tables/PCA_variance.csv`. The enrichment script saves mapping coverage and the exact one-to-one mapping used in `results/tables/GO_mapping_summary.csv` and `results/tables/clean_ensembl_entrez_mapping.csv`. The report reads these generated values directly.

## Limitations

- The dataset contains only eight samples, with one treated and one untreated sample per cell line. The small sample size limits statistical power and generalisability.
- The model estimates a common treatment effect across cell lines; it does not test treatment-by-cell-line interactions.
- Gene Ontology enrichment depends on identifier mapping and annotation coverage. Some Ensembl identifiers may not map to Entrez identifiers.
- GO over-representation does not demonstrate pathway activation or suppression.
- RNA-seq transcript abundance does not directly measure protein abundance or biological function.
- The selected-gene checks use the same dataset as the differential expression analysis and are not independent validation.

## References

1. Himes, B. E., et al. (2014). RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLOS ONE*. [https://doi.org/10.1371/journal.pone.0099625](https://doi.org/10.1371/journal.pone.0099625)
2. Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology, 15*, 550. [https://doi.org/10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
3. Yu, G., Wang, L. G., Han, Y., & He, Q. Y. (2012). clusterProfiler: An R package for comparing biological themes among gene clusters. *OMICS, 16*(5), 284–287. [https://doi.org/10.1089/omi.2011.0118](https://doi.org/10.1089/omi.2011.0118)
4. Bioconductor. [airway: RNA-seq dataset from airway smooth muscle cells](https://bioconductor.org/packages/airway/).

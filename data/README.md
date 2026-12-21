# Data

This project uses the publicly available `airway` RNA-seq dataset distributed through Bioconductor.

The dataset is installed with the `airway` package when running `scripts/00_setup.R`. The raw count matrix is loaded directly from that package by the analysis scripts; it is not duplicated in this repository.

Dataset publication: Himes et al. (2014), PLOS ONE.  
GEO accession: [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).  
Bioconductor package: [airway](https://bioconductor.org/packages/airway/).

Sample metadata and derived analysis outputs are written to `results/tables/`.

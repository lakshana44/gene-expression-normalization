# Gene Expression Normalization
Comparative analysis of microarray and RNA-seq normalization methods using R and Bioconductor.

# Comparative Analysis of Gene Expression Normalization

A computational comparison of normalization methods in microarray and RNA-seq gene expression data using R and Bioconductor.

## Objective

To evaluate normalization methods, assess sample-level expression distributions, and investigate their implications for downstream differential gene expression analysis.

## Datasets

| Platform | Dataset | Samples |
|---|---|---:|
| Microarray | GEO GSE7894 | 29 |
| RNA-seq | Bioconductor airway | 8 |

## Methodology

### Microarray Analysis
- Raw CEL file retrieval and preprocessing
- Quantile normalization
- Robust Multi-array Average (RMA)
- Differential expression analysis using limma
- Expression distribution and statistical evaluation

### RNA-seq Analysis
- Gene count preprocessing
- DESeq2 median-of-ratios normalization
- Trimmed Mean of M-values (TMM) normalization
- Principal Component Analysis (PCA)
- Differential expression analysis using DESeq2 and edgeR

## Key Results

| Metric | Result |
|---|---:|
| DESeq2 significant genes | 3,993 |
| edgeR significant genes | 3,704 |
| Common significant genes | 3,418 |
| Jaccard similarity | 79.88% |

The results demonstrate substantial agreement between the two RNA-seq analysis workflows, while highlighting differences in their significant-gene sets.

## Results Visualization

### RNA-seq Principal Component Analysis

![RNA-seq PCA](results/rnaseq_PCA.png)

### Additional Results

- [Microarray expression distributions](results/microarray_distributions.pdf)
- [RNA-seq expression distributions](results/rnaseq_distributions.pdf)
- [Microarray p-value distribution](results/microarray_pvalues.pdf)
- [RNA-seq method comparison](results/rnaseq_method_comparison.csv)

## Technologies Used

R, RStudio, Bioconductor, GEOquery, affy, preprocessCore, limma, DESeq2, edgeR and SummarizedExperiment.

## Repository Structure

- `microarray_analysis.R` — Microarray analysis workflow
- `rnaseq_analysis.R` — RNA-seq analysis workflow
- `results/` — Statistical outputs, visualizations and session information

## Reproducing the Analysis

Open the repository directory in RStudio and execute:

```r
source("microarray_analysis.R")
source("rnaseq_analysis.R")
```

The scripts retrieve the required datasets and generate analytical outputs in the results directory.

## Limitations

The findings are specific to the selected datasets and analytical workflows. Differences in differential expression results cannot be attributed solely to normalization, as DESeq2 and edgeR also differ in statistical modelling.

## Author

Lakshana J V  
B.Tech Bioinformatics  
SASTRA Deemed to be University

Academic Project | October 2026

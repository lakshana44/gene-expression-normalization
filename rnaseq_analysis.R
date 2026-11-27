# RNA-seq normalization and differential expression | airway dataset
# Run from the repository root.
# Install missing dependencies
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
packages <- c("airway", "SummarizedExperiment", "DESeq2", "edgeR", "ggplot2")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)

# 1. Load packages and dataset
dir.create("results", showWarnings = FALSE)
library(airway)
library(SummarizedExperiment)
library(DESeq2)
library(edgeR)

# Load the dataset
data("airway", package = "airway")

# Extract counts and sample information
count_matrix <- assay(airway, "counts")
sample_info <- as.data.frame(colData(airway))

# Check the results
dim(count_matrix)
sample_info[, c("cell", "dex")]

# Set up the experimental design
sample_info$dex <- factor(
  sample_info$dex,
  levels = c("untrt", "trt")
)

sample_info$cell <- factor(sample_info$cell)

stopifnot(identical(rownames(sample_info), colnames(count_matrix)))

# 2. DESeq2 median-of-ratios normalization
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ cell + dex
)

dds <- estimateSizeFactors(dds)

deseq2_factors <- sizeFactors(dds)

deseq2_norm <- counts(
  dds,
  normalized = TRUE
)

# 3. edgeR TMM normalization
dge <- DGEList(counts = count_matrix)

dge <- calcNormFactors(
  dge,
  method = "TMM"
)

tmm_factors <- dge$samples$norm.factors

tmm_logcpm <- cpm(
  dge,
  log = TRUE,
  prior.count = 1
)

# Compare normalization factors
factor_summary <- data.frame(
  Sample = colnames(count_matrix),
  DESeq2_size_factor = deseq2_factors,
  TMM_factor = tmm_factors,
  Library_size = colSums(count_matrix)
)

print(factor_summary)

write.csv(
  factor_summary,
  "results/rnaseq_normalization_factors.csv",
  row.names = FALSE
)

pdf(
  "results/rnaseq_distributions.pdf",
  width = 10,
  height = 7
)

boxplot(
  log2(deseq2_norm + 1),
  outline = FALSE,
  las = 2,
  main = "DESeq2 Normalized Counts",
  ylab = "Log2 normalized counts"
)

boxplot(
  tmm_logcpm,
  outline = FALSE,
  las = 2,
  main = "TMM Log-CPM",
  ylab = "Log2 counts per million"
)

dev.off()

library(ggplot2)

# 4. PCA: variance-stabilize the count data
vsd <- vst(dds, blind = TRUE)

# Calculate PCA coordinates
pca_data <- plotPCA(
  vsd,
  intgroup = c("dex", "cell"),
  returnData = TRUE
)

percent_variance <- round(
  100 * attr(pca_data, "percentVar")
)

# Create the plot
p <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = dex,
    shape = cell
  )
) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percent_variance[1], "%")) +
  ylab(paste0("PC2: ", percent_variance[2], "%")) +
  ggtitle("PCA of RNA-seq Samples") +
  theme_minimal()

print(p)

ggsave(
  "results/rnaseq_PCA.png",
  plot = p,
  width = 8,
  height = 6,
  dpi = 300
)

# Check output files
list.files("results")

# Inspect normalization factors
print(factor_summary)

# Check PCA variance
percent_variance

# 5. Differential expression with DESeq2
dds_de <- DESeq(dds)

res <- results(
  dds_de,
  contrast = c("dex", "trt", "untrt")
)

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

# Save all results
write.csv(
  res_df,
  "results/deseq2_differential_expression.csv",
  row.names = FALSE
)

# Count genes meeting the adjusted p-value threshold
sum(res_df$padj < 0.05, na.rm = TRUE)

# Show the top results
head(
  res_df[order(res_df$padj), ],
  10
)

# 6. Differential expression with edgeR
dge <- DGEList(counts = count_matrix)

# Apply TMM normalization
dge <- calcNormFactors(dge, method = "TMM")

# Use the same cell-line and treatment design
design <- model.matrix(
  ~ cell + dex,
  data = sample_info
)

# Estimate dispersion and fit the model
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)

# Test the treatment effect
treatment_column <- which(
  colnames(design) == "dextrt"
)

qlf <- glmQLFTest(
  fit,
  coef = treatment_column
)

# Extract and save results
tmm_results <- topTags(
  qlf,
  n = Inf
)$table

write.csv(
  tmm_results,
  "results/edgeR_TMM_differential_expression.csv"
)

# Count significant genes
sum(tmm_results$FDR < 0.05, na.rm = TRUE)

# 7. Compare significant gene sets
deseq_significant <- rownames(
  res_df[
    !is.na(res_df$padj) & res_df$padj < 0.05,
  ]
)

tmm_significant <- rownames(
  tmm_results[
    !is.na(tmm_results$FDR) &
      tmm_results$FDR < 0.05,
  ]
)

# Agreement between methods
common_genes <- intersect(
  deseq_significant,
  tmm_significant
)

union_genes <- union(
  deseq_significant,
  tmm_significant
)

jaccard <- if (length(union_genes)) length(common_genes) / length(union_genes) else NA_real_

cat("DESeq2 significant genes:", length(deseq_significant), "\n")
cat("edgeR/TMM significant genes:", length(tmm_significant), "\n")
cat("Significant in both:", length(common_genes), "\n")
cat("Significant in either:", length(union_genes), "\n")
cat(
  "Jaccard similarity:",
  round(jaccard, 3),
  "\n"
)

comparison_summary <- data.frame(
  Metric = c(
    "DESeq2 significant genes",
    "edgeR/TMM significant genes",
    "Significant in both",
    "Significant in either",
    "Jaccard similarity"
  ),
  Value = c(
    length(deseq_significant),
    length(tmm_significant),
    length(common_genes),
    length(union_genes),
    jaccard
  )
)

write.csv(
  comparison_summary,
  "results/rnaseq_method_comparison.csv",
  row.names = FALSE
)

print(comparison_summary)
writeLines(capture.output(sessionInfo()), "results/rnaseq_session_info.txt")

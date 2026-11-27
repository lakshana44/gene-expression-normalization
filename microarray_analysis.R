# Microarray normalization and differential expression | GEO GSE7894
# Run from the repository root.
# Install missing dependencies
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
packages <- c("GEOquery", "affy", "limma", "preprocessCore", "R.utils", "Biobase")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)

library(GEOquery)
library(affy)
library(limma)
library(preprocessCore)
library(Biobase)

# 1. Download and extract raw CEL files
root <- "data/microarray"
dir.create(root, recursive = TRUE, showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
getGEOSuppFiles("GSE7894", baseDir = root, makeDirectory = TRUE)
study_dir <- file.path(root, "GSE7894")
extracted <- file.path(study_dir, "extracted")
dir.create(extracted, showWarnings = FALSE)
archives <- list.files(study_dir, pattern = "RAW[.]tar$", full.names = TRUE, ignore.case = TRUE)
for (archive in archives) untar(archive, exdir = extracted)
compressed <- list.files(study_dir, pattern = "[.]CEL[.]gz$", recursive = TRUE,
                         full.names = TRUE, ignore.case = TRUE)
for (f in compressed) {
  if (!file.exists(sub("[.]gz$", "", f, ignore.case = TRUE))) {
    R.utils::gunzip(f, remove = FALSE)
  }
}
cel_files <- list.files(study_dir, pattern = "[.]CEL$", recursive = TRUE,
                        full.names = TRUE, ignore.case = TRUE)
stopifnot(length(cel_files) > 0)
raw <- ReadAffy(filenames = cel_files)

# 2. Compare raw intensities, quantile normalization and RMA
probe_raw <- pm(raw)
probe_quantile <- normalize.quantiles(probe_raw)
colnames(probe_quantile) <- colnames(probe_raw)
rma_matrix <- exprs(rma(raw))
stopifnot(identical(colnames(probe_raw), colnames(rma_matrix)))
raw_log <- log2(probe_raw + 1)
quantile_log <- log2(probe_quantile + 1)

# 3. Distribution plots and sample summaries
pdf("results/microarray_distributions.pdf", width = 10, height = 7)
boxplot(raw_log, outline = FALSE, las = 2, main = "Raw Microarray Intensities", ylab = "Log2 intensity")
boxplot(quantile_log, outline = FALSE, las = 2, main = "Quantile-Normalized Intensities", ylab = "Log2 intensity")
boxplot(rma_matrix, outline = FALSE, las = 2, main = "RMA-Normalized Expression", ylab = "Log2 expression")
dev.off()
summary_table <- data.frame(Sample = colnames(rma_matrix),
  Median = apply(rma_matrix, 2, median), IQR = apply(rma_matrix, 2, IQR), Mean = colMeans(rma_matrix))
write.csv(summary_table, "results/microarray_summary.csv", row.names = FALSE)
comparison <- data.frame(Sample = colnames(rma_matrix),
  Raw_Median = apply(raw_log, 2, median), Raw_IQR = apply(raw_log, 2, IQR),
  Quantile_Median = apply(quantile_log, 2, median), Quantile_IQR = apply(quantile_log, 2, IQR),
  RMA_Median = apply(rma_matrix, 2, median), RMA_IQR = apply(rma_matrix, 2, IQR))
write.csv(comparison, "results/microarray_method_comparison.csv", row.names = FALSE)

# 4. Match expression columns to GEO sample metadata
sample_ids <- sub("[.]CEL$", "", basename(colnames(rma_matrix)), ignore.case = TRUE)
gse <- getGEO("GSE7894", GSEMatrix = TRUE)
pheno <- pData(gse[[1]])
idx <- match(sample_ids, pheno$geo_accession)
stopifnot(!anyNA(idx), !anyDuplicated(sample_ids))
titles <- pheno$title[idx]
low <- grepl("LowSES", titles, ignore.case = TRUE)
high <- grepl("HighSES", titles, ignore.case = TRUE)
stopifnot(all(xor(low, high)))
group <- factor(ifelse(low, "LowSES", "HighSES"), levels = c("HighSES", "LowSES"))
print(table(group))
write.csv(data.frame(Sample = sample_ids, Title = titles, Group = group),
          "results/microarray_sample_groups.csv", row.names = FALSE)

# 5. Differential expression: LowSES versus HighSES
design <- model.matrix(~ group)
fit <- eBayes(lmFit(rma_matrix, design))
de_results <- topTable(fit, coef = "groupLowSES", number = Inf, adjust.method = "BH")
write.csv(de_results, "results/microarray_limma_results.csv")
cat("Significant probe sets (adjusted p < 0.05):", sum(de_results$adj.P.Val < 0.05, na.rm = TRUE), "\n")
pdf("results/microarray_pvalues.pdf")
hist(de_results$P.Value, breaks = 30, main = "Microarray unadjusted p-values", xlab = "P-value")
dev.off()
writeLines(capture.output(sessionInfo()), "results/microarray_session_info.txt")

# Build the DESeq2 object for one analysis, filter low-count genes, fit the
# model, and write the diagnostics: a PCA plot, the component scores, and the
# association of each component with sample-sheet columns and library metrics.

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "output")
sink(log, type = "message")

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})
source(file.path(snakemake@scriptdir, "lib", "pc_association.R"))
source(file.path(snakemake@scriptdir, "lib", "collapse_runs.R"))
source(file.path(snakemake@scriptdir, "lib", "column_types.R"))

txi <- readRDS(snakemake@input[["txi"]])
runs <- read.delim(snakemake@input[["samples"]], colClasses = "character")
sheet <- collapse_sheet(runs)
metrics <- collapse_metrics(read.delim(snakemake@input[["metrics"]], stringsAsFactors = FALSE), runs)
dropped <- setdiff(names(runs), names(sheet))
if (length(dropped)) {
  cat("columns left out because they differ between runs of one sample:", paste(dropped, collapse = ", "), "\n")
}

coldata <- sheet[match(colnames(txi$counts), sheet$sample), , drop = FALSE]
stopifnot(!anyNA(coldata$sample))
metric_columns <- setdiff(names(metrics)[vapply(metrics, is.numeric, logical(1))], names(coldata))
coldata <- cbind(coldata, metrics[match(coldata$sample, metrics$sample), metric_columns, drop = FALSE])
markers <- read.delim(snakemake@input[["markers"]], stringsAsFactors = FALSE)
panel_columns <- setdiff(names(markers), c("sample", names(coldata)))
coldata <- cbind(coldata, markers[match(coldata$sample, markers$sample), panel_columns, drop = FALSE])
rownames(coldata) <- coldata$sample

categorical <- unique(c(unlist(snakemake@params[["factors"]]), snakemake@params[["subject"]]))
coldata <- set_column_types(coldata, categorical, as.character(unlist(snakemake@params[["continuous"]])))

design <- as.formula(snakemake@params[["design"]])
for (term in intersect(all.vars(design), names(coldata))) {
  cat("design term", term, "is",
      if (is.factor(coldata[[term]])) paste("categorical with", nlevels(coldata[[term]]), "levels") else "continuous", "\n")
}
dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = design)

# Pre-filtering: independent of the design, so it does not bias the test.
min_count <- as.integer(snakemake@params[["min_count"]])
min_samples <- as.integer(snakemake@params[["min_samples"]])
keep <- rowSums(counts(dds) >= min_count) >= min_samples
cat("samples:", ncol(dds), "\n")
cat("genes before filtering:", nrow(dds), "\n")
dds <- dds[keep, ]
cat("genes after filtering:", nrow(dds), "\n")

if (isTRUE(snakemake@params[["fit"]])) {
  dds <- DESeq(dds)
} else {
  cat("no contrasts: size factors only, no model fit\n")
  dds <- estimateSizeFactors(dds)
}
saveRDS(dds, snakemake@output[["dds"]])

# vst() subsamples 1,000 genes and stops below that number.
vsd <- if (nrow(dds) >= 1000) {
  vst(dds, blind = TRUE)
} else {
  varianceStabilizingTransformation(dds, blind = TRUE)
}
saveRDS(vsd, snakemake@output[["vst"]])

pcs <- pc_scores(assay(vsd), n_top = 500, n_pc = 5)
scores <- data.frame(sample = rownames(pcs$scores), pcs$scores, check.names = FALSE)
write.table(scores, snakemake@output[["scores"]], sep = "\t", quote = FALSE, row.names = FALSE)

covariates <- as.data.frame(colData(dds))
covariates <- covariates[, setdiff(names(covariates), c("run", "sample", "sizeFactor")), drop = FALSE]
associations <- pc_associations(pcs$scores, pcs$percent, covariates)
write.table(associations, snakemake@output[["associations"]], sep = "\t", quote = FALSE, row.names = FALSE)
cat("component associations at padj < 0.05:", sum(associations$padj < 0.05, na.rm = TRUE), "\n")

group <- snakemake@params[["pca_group"]]
pca <- data.frame(pcs$scores[, 1:2], name = rownames(pcs$scores))
pca$group <- if (is.null(group)) "all" else as.factor(coldata[[group]])
pct <- round(pcs$percent)

p <- ggplot(pca, aes(PC1, PC2, colour = group, label = name)) +
  geom_point(size = 3) +
  labs(
    x = paste0("PC1: ", pct[1], "% variance"),
    y = paste0("PC2: ", pct[2], "% variance"),
    colour = group
  ) +
  theme_bw()
if (nrow(pca) <= 24) p <- p + geom_text(vjust = -1, size = 3, show.legend = FALSE)

ggsave(snakemake@output[["pca"]], p, width = 7, height = 5, dpi = 200)
sessionInfo()

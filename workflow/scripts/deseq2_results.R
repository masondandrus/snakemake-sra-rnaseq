# Extract one contrast, apply LFC shrinkage, and write the results table and
# an MA plot. The table holds every modeled gene: genes without an adjusted
# p-value stay in it, and padj_status says why the value is missing.

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "output")
sink(log, type = "message")

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

source(file.path(snakemake@scriptdir, "lib", "results_table.R"))

dds <- readRDS(snakemake@input[["dds"]])
t2g <- read.delim(snakemake@input[["tx2gene"]], stringsAsFactors = FALSE)
sym <- t2g[!duplicated(t2g$gene_id), c("gene_id", "gene_symbol")]
contrast <- unlist(snakemake@params[["contrast"]])
alpha <- as.numeric(snakemake@params[["alpha"]])
shrink <- snakemake@params[["shrink"]]
min_count <- as.integer(snakemake@params[["min_count"]])
fraction <- as.numeric(snakemake@params[["detection"]])

stopifnot(length(contrast) == 3)
cat("contrast:", paste(contrast, collapse = " / "), "\n")

detection <- contrast_detection(counts(dds), dds[[contrast[1]]], contrast, min_count, fraction)
cat("detection rule: at least", detection$n_required[1], "samples of the two groups with",
    min_count, "or more counts; genes left out:", sum(detection$reason == "low_detection"),
    "; genes with zero counts in one group:", sum(detection$reason == "zero_in_one_group"), "\n")
model <- attr(dds, "modelMatrix")
if (is.null(model)) model <- model.matrix(design(dds), as.data.frame(colData(dds)))
cooks_cutoff <- qf(0.99, ncol(model), ncol(dds) - ncol(model))
influence <- contrast_influence(assays(dds)[["cooks"]], counts(dds, normalized = TRUE),
                                dds[[contrast[1]]], contrast, cooks_cutoff)
dropped <- if (any(!detection$keep)) {
  results(dds[!detection$keep, ], contrast = contrast, independentFiltering = FALSE)
} else {
  NULL
}
n_all <- nrow(dds)
dds <- dds[detection$keep, ]

wald <- results(dds, contrast = contrast, alpha = alpha)
final <- wald

if (shrink != "none") {
  # apeglm needs a coefficient name, so relevel to the denominator first.
  if (shrink == "apeglm") {
    factor_name <- contrast[1]
    dds[[factor_name]] <- relevel(dds[[factor_name]], ref = contrast[3])
    dds <- nbinomWaldTest(dds, quiet = TRUE)
    coef_name <- paste0(factor_name, "_", contrast[2], "_vs_", contrast[3])
    if (coef_name %in% resultsNames(dds)) {
      final <- lfcShrink(dds, coef = coef_name, type = "apeglm", res = wald)
    } else {
      cat("apeglm coefficient not found; falling back to ashr\n")
      final <- lfcShrink(dds, contrast = contrast, type = "ashr", res = wald)
      shrink <- "ashr (fallback from apeglm)"
    }
  } else {
    final <- lfcShrink(dds, contrast = contrast, type = shrink, res = wald)
  }
}
cat("shrinkage:", shrink, "\n")

df <- assemble_results(wald, final, sym, dropped = dropped, detection = detection, influence = influence)
stopifnot(nrow(df) == n_all)
write.table(df, snakemake@output[["tsv"]], sep = "\t", quote = FALSE, row.names = FALSE)

cat("genes in the model:", nrow(df), "\n")
print(table(padj_status = df$padj_status))
significant <- !is.na(df$padj) & df$padj < alpha
cat("significant at padj <", alpha, ":", sum(significant), "\n")
carried <- significant & df$cooks_outlier
cat("of these, genes with a Cook's distance above", round(cooks_cutoff, 2), "in one sample:", sum(carried), "\n")
if (any(carried)) {
  print(df[carried, c("gene_symbol", "padj", "max_cooks", "max_cooks_sample", "top_sample_share")], row.names = FALSE)
}

png(snakemake@output[["ma"]], width = 1400, height = 1000, res = 200)
plotMA(final, alpha = alpha, main = paste(contrast[2], "vs", contrast[3]))
dev.off()

sessionInfo()

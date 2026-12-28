# Refit a model with shuffled labels and count genes at adjusted p < alpha.
#
# For one contrast, the labels of its factor are permuted among the samples of
# its two groups. Every other sample keeps its label, and every other column
# stays with its sample. A shuffled fit shows how many genes the contrast
# reports when the two groups do not differ, with the same counts, covariates
# and rules as the real fit. Needs results_table.R and contrast_test.R.

shuffle_within <- function(coldata, contrast, seed) {
  set.seed(seed)
  rows <- which(as.character(coldata[[contrast[1]]]) %in% contrast[2:3])
  coldata[[contrast[1]]][rows] <- coldata[[contrast[1]]][rows[sample.int(length(rows))]]
  coldata
}

refit <- function(dds, coldata) {
  keep <- setdiff(names(coldata), c("sizeFactor", "replaceable"))
  fresh <- DESeq2::DESeqDataSetFromMatrix(DESeq2::counts(dds), coldata[, keep, drop = FALSE],
                                          DESeq2::design(dds))
  if (!is.null(DESeq2::sizeFactors(dds))) DESeq2::sizeFactors(fresh) <- DESeq2::sizeFactors(dds)
  suppressMessages(DESeq2::DESeq(fresh, quiet = TRUE))
}

count_hits <- function(dds, name, contrast, min_count, fraction, alpha) {
  contrast <- unlist(contrast)
  model <- attr(dds, "modelMatrix")
  cutoff <- qf(0.99, ncol(model), ncol(dds) - ncol(model))
  tested <- test_contrast(dds, contrast, min_count, fraction, alpha)
  padj <- contrast_padj(tested)
  hits <- names(padj)[padj < alpha]
  influence <- contrast_influence(SummarizedExperiment::assays(dds)[["cooks"]],
                                  DESeq2::counts(dds, normalized = TRUE),
                                  dds[[contrast[1]]], contrast, cutoff)
  data.frame(contrast = name, tested = length(padj), hits = length(hits),
             hits_cooks_outlier = sum(influence[hits, "cooks_outlier"]),
             share_p_below_0.05 = round(mean(tested$wald$pvalue < 0.05, na.rm = TRUE), 4),
             stringsAsFactors = FALSE)
}

# One row per contrast: the real count, and how the shuffled counts compare
# with it. A failed shuffle (NA hits) is left out and counted in
# `shuffles_failed`. `share_at_least_real` counts the real labels as one of
# the arrangements: (k + 1) / (n + 1). With no fitted shuffle the share is NA,
# because one arrangement alone says nothing. The script adds `arrangements`,
# the number of distinct ways to split the samples.
summarize_shuffles <- function(table) {
  real <- table[table$labels == "real", ]
  shuffled <- table[table$labels != "real", ]
  rows <- lapply(real$contrast, function(name) {
    real_hits <- real$hits[real$contrast == name]
    requested <- shuffled$hits[shuffled$contrast == name]
    counts <- requested[!is.na(requested)]
    data.frame(contrast = name, hits_real = real_hits, shuffles = length(counts),
               shuffles_failed = sum(is.na(requested)),
               shuffles_with_any_hit = sum(counts > 0),
               shuffles_with_at_least_real = sum(counts >= real_hits),
               share_at_least_real = if (length(counts)) {
                 round((sum(counts >= real_hits) + 1) / (length(counts) + 1), 4)
               } else {
                 NA_real_
               },
               median_hits_shuffled = if (length(counts)) median(counts) else NA_real_,
               max_hits_shuffled = if (length(counts)) max(counts) else NA_real_,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Test one contrast. Needs DESeq2 and results_table.R.
#
# Genes that pass the detection rule get the Wald test. A gene with zero
# counts in every sample of one group has no finite fold change, and its Wald
# statistic is unreliable, so it gets a likelihood ratio test: the full design
# against the design without the coefficient of this contrast.

contrast_lrt <- function(dds, contrast) {
  factor_name <- contrast[1]
  dds[[factor_name]] <- stats::relevel(factor(dds[[factor_name]]), ref = contrast[3])
  full <- stats::model.matrix(DESeq2::design(dds), as.data.frame(SummarizedExperiment::colData(dds)))
  column <- paste0(factor_name, contrast[2])
  if (!column %in% colnames(full)) {
    stop("the design has no coefficient '", column, "' for the likelihood ratio test")
  }
  reduced <- full[, colnames(full) != column, drop = FALSE]
  fit <- DESeq2::nbinomLRT(dds, full = full, reduced = reduced, quiet = TRUE)
  res <- DESeq2::results(fit, independentFiltering = FALSE, cooksCutoff = FALSE)
  data.frame(lrt = res$stat, pvalue = res$pvalue, row.names = rownames(res))
}

test_contrast <- function(dds, contrast, min_count, fraction, alpha) {
  detection <- contrast_detection(DESeq2::counts(dds), dds[[contrast[1]]], contrast, min_count, fraction)
  dropped <- if (any(!detection$keep)) {
    DESeq2::results(dds[!detection$keep, ], contrast = contrast, independentFiltering = FALSE)
  } else {
    NULL
  }
  on_off <- rownames(detection)[detection$reason == "zero_in_one_group"]
  lrt <- if (length(on_off)) contrast_lrt(dds[on_off, ], contrast) else NULL
  kept <- dds[detection$keep, ]
  wald <- DESeq2::results(kept, contrast = contrast, alpha = alpha)
  cutoff <- S4Vectors::metadata(wald)$filterThreshold
  list(detection = detection, dropped = dropped, lrt = lrt, kept = kept, wald = wald,
       base_mean_cutoff = if (is.null(cutoff) || is.na(cutoff)) 0 else as.numeric(cutoff))
}

# Adjusted p-values of one contrast, named by gene, for both tests together.
contrast_padj <- function(tested) {
  wald <- as.data.frame(tested$wald)
  lrt <- NULL
  if (!is.null(tested$lrt)) {
    lrt <- tested$lrt
    lrt$baseMean <- as.data.frame(tested$dropped)[rownames(lrt), "baseMean"]
  }
  pooled_padj(wald, lrt, tested$base_mean_cutoff)
}

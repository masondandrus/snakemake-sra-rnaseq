# Assemble the per-contrast results table. Every modeled gene keeps its row.
#
# wald:  DESeq2 results() output before shrinkage (carries stat, pvalue, padj)
# final: the same contrast after shrinkage, or `wald` itself when shrinkage is off
# sym:   data frame with gene_id and gene_symbol

# Samples of a contrast's two groups in which each gene reaches min_count, and
# whether that number reaches `fraction` of the smaller group's size. The rule
# uses no group labels beyond membership in the contrast.
#
# DESeq2's Wald test gives very small p-values to a gene that is absent from
# every sample of one group and present in a few samples of the other, so a
# gene below the requirement is left out of the test for that contrast.
contrast_detection <- function(counts, group, contrast, min_count, fraction) {
  group <- as.character(group)
  numerator <- group == contrast[2]
  denominator <- group == contrast[3]
  required <- ceiling(fraction * min(sum(numerator), sum(denominator)))
  hit <- counts >= min_count
  out <- data.frame(
    n_detected_numerator = rowSums(hit[, numerator, drop = FALSE]),
    n_detected_denominator = rowSums(hit[, denominator, drop = FALSE]),
    row.names = rownames(counts)
  )
  out$n_required <- required
  out$keep <- out$n_detected_numerator + out$n_detected_denominator >= required
  out
}

padj_status <- function(base_mean, pvalue, padj) {
  ifelse(!is.na(padj), "tested",
    ifelse(base_mean == 0, "no_counts",
      ifelse(is.na(pvalue), "count_outlier", "independent_filtering")))
}

# dropped:   results for genes left out by contrast_detection, or NULL
# detection: output of contrast_detection for every gene, or NULL
assemble_results <- function(wald, final, sym, dropped = NULL, detection = NULL) {
  stopifnot(identical(rownames(wald), rownames(final)))
  # A shrunken result has no stat column, so only the two columns that the
  # table takes from `final` are read from it.
  columns <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
  shrunken <- c("log2FoldChange", "lfcSE")
  wald <- as.data.frame(wald)[, columns]
  final <- as.data.frame(final)[, shrunken]
  dropped_ids <- character()
  if (!is.null(dropped) && nrow(dropped)) {
    dropped <- as.data.frame(dropped)[, columns]
    dropped$padj <- NA_real_
    dropped_ids <- rownames(dropped)
    wald <- rbind(wald, dropped)
    final <- rbind(final, data.frame(log2FoldChange = rep(NA_real_, nrow(dropped)),
                                     lfcSE = NA_real_, row.names = dropped_ids))
  }
  df <- data.frame(
    gene_id = rownames(wald),
    baseMean = wald$baseMean,
    log2FoldChange = final$log2FoldChange,
    lfcSE = final$lfcSE,
    stat = wald$stat,
    pvalue = wald$pvalue,
    padj = wald$padj,
    log2FoldChange_unshrunk = wald$log2FoldChange,
    stringsAsFactors = FALSE
  )
  df$padj_status <- padj_status(df$baseMean, df$pvalue, df$padj)
  df$padj_status[df$gene_id %in% dropped_ids] <- "low_detection"
  extra <- character()
  if (!is.null(detection)) {
    extra <- c("n_detected_numerator", "n_detected_denominator")
    df[extra] <- detection[df$gene_id, extra]
  }
  df$gene_symbol <- sym$gene_symbol[match(df$gene_id, sym$gene_id)]
  df$gene_symbol[is.na(df$gene_symbol)] <- ""
  df <- df[order(is.na(df$padj), df$padj, -abs(df$stat)), ]
  rownames(df) <- NULL
  df[, c("gene_id", "gene_symbol", "baseMean", "log2FoldChange", "lfcSE",
         "stat", "pvalue", "padj", "log2FoldChange_unshrunk", "padj_status", extra)]
}

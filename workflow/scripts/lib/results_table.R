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
# gene below the requirement is left out of the test for that contrast
# (reason "low_detection"). A gene with zero counts in every sample of one
# group has no finite fold change, whatever its detection in the other group;
# it is left out too (reason "zero_in_one_group") and stays in the table with
# its detection counts and `detection_p`, the two-sided Fisher exact p-value
# for the number of samples reaching min_count in each group.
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
  enough <- out$n_detected_numerator + out$n_detected_denominator >= required
  zero <- rowSums(counts[, numerator, drop = FALSE]) == 0 |
    rowSums(counts[, denominator, drop = FALSE]) == 0
  out$reason <- ifelse(!enough, "low_detection", ifelse(zero, "zero_in_one_group", ""))
  if (fraction <= 0) out$reason <- ""
  out$keep <- out$reason == ""
  out$detection_p <- NA_real_
  on_off <- which(out$reason == "zero_in_one_group")
  out$detection_p[on_off] <- vapply(on_off, function(i) {
    a <- out$n_detected_numerator[i]
    b <- out$n_detected_denominator[i]
    fisher.test(matrix(c(a, sum(numerator) - a, b, sum(denominator) - b), 2))$p.value
  }, numeric(1))
  out
}

# Largest Cook's distance among the samples of a contrast's two groups, the
# sample that holds it, and the largest share that one sample holds of the
# gene's normalized counts in those samples. DESeq2 neither flags nor replaces
# a count outlier when the design holds a continuous term, so these columns
# show when one library carries a result. `cutoff` is DESeq2's own threshold,
# the 99th percentile of F(p, m - p).
contrast_influence <- function(cooks, normalized, group, contrast, cutoff) {
  in_contrast <- as.character(group) %in% contrast[2:3]
  normalized <- normalized[, in_contrast, drop = FALSE]
  total <- rowSums(normalized)
  out <- data.frame(
    max_cooks = NA_real_,
    max_cooks_sample = NA_character_,
    top_sample_share = ifelse(total > 0, apply(normalized, 1, max) / total, NA_real_),
    row.names = rownames(normalized),
    stringsAsFactors = FALSE
  )
  if (!is.null(cooks)) {
    cooks <- cooks[, in_contrast, drop = FALSE]
    filled <- cooks
    filled[is.na(filled)] <- -Inf
    top <- max.col(filled, ties.method = "first")
    value <- cooks[cbind(seq_len(nrow(cooks)), top)]
    out$max_cooks <- value
    out$max_cooks_sample <- ifelse(is.na(value), NA_character_, colnames(cooks)[top])
  }
  out$cooks_outlier <- !is.na(out$max_cooks) & out$max_cooks > cutoff
  out
}

padj_status <- function(base_mean, pvalue, padj) {
  ifelse(!is.na(padj), "tested",
    ifelse(base_mean == 0, "no_counts",
      ifelse(is.na(pvalue), "count_outlier", "independent_filtering")))
}

# dropped:   results for genes left out by contrast_detection, or NULL
# detection: output of contrast_detection for every gene, or NULL
# influence: output of contrast_influence for every gene, or NULL
assemble_results <- function(wald, final, sym, dropped = NULL, detection = NULL, influence = NULL) {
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
  is_dropped <- df$gene_id %in% dropped_ids
  df$padj_status[is_dropped] <- if (!is.null(detection) && "reason" %in% names(detection)) {
    detection[df$gene_id[is_dropped], "reason"]
  } else {
    "low_detection"
  }
  extra <- character()
  if (!is.null(detection)) {
    extra <- intersect(c("n_detected_numerator", "n_detected_denominator", "detection_p"),
                       names(detection))
    df[extra] <- detection[df$gene_id, extra]
  }
  if (!is.null(influence)) {
    columns <- c("max_cooks", "max_cooks_sample", "top_sample_share", "cooks_outlier")
    df[columns] <- influence[df$gene_id, columns]
    extra <- c(extra, columns)
  }
  df$gene_symbol <- sym$gene_symbol[match(df$gene_id, sym$gene_id)]
  df$gene_symbol[is.na(df$gene_symbol)] <- ""
  df <- df[order(is.na(df$padj), df$padj, -abs(df$stat)), ]
  rownames(df) <- NULL
  df[, c("gene_id", "gene_symbol", "baseMean", "log2FoldChange", "lfcSE",
         "stat", "pvalue", "padj", "log2FoldChange_unshrunk", "padj_status", extra)]
}

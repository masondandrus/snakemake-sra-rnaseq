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
  zero_numerator <- rowSums(counts[, numerator, drop = FALSE]) == 0
  zero_denominator <- rowSums(counts[, denominator, drop = FALSE]) == 0
  zero <- zero_numerator | zero_denominator
  out$zero_group <- ifelse(zero_numerator & zero_denominator, "both",
                           ifelse(zero_numerator, "numerator", ifelse(zero_denominator, "denominator", "")))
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

# Benjamini-Hochberg over the genes of both tests. `wald` holds DESeq2's
# results for the genes that got the Wald test: a gene without a padj there
# failed independent filtering or the Cook's cutoff and stays without one.
# `lrt` holds baseMean and pvalue of the genes that got the likelihood ratio
# test, or NULL; they pass the same baseMean cutoff as the Wald genes.
pooled_padj <- function(wald, lrt = NULL, base_mean_cutoff = 0) {
  p <- wald$pvalue[!is.na(wald$padj)]
  names(p) <- rownames(wald)[!is.na(wald$padj)]
  if (!is.null(lrt) && nrow(lrt)) {
    pass <- !is.na(lrt$pvalue) & lrt$baseMean >= base_mean_cutoff
    p <- c(p, stats::setNames(lrt$pvalue[pass], rownames(lrt)[pass]))
  }
  stats::p.adjust(p, method = "BH")
}

# Direction of a gene at zero in one group: down when the numerator group is
# the one at zero, up when the denominator group is. Without that column the
# sign of the Wald estimate is used. A gene with neither gets no direction, so
# it gets no statistic and stays out of the enrichment ranking.
lrt_direction <- function(ids, detection, dropped) {
  direction <- rep(NA_real_, length(ids))
  if (!is.null(detection) && "zero_group" %in% names(detection)) {
    zero_group <- detection[ids, "zero_group"]
    direction <- ifelse(zero_group == "numerator", -1, ifelse(zero_group == "denominator", 1, NA_real_))
  }
  estimate <- sign(dropped[ids, "log2FoldChange"])
  estimate[!is.na(estimate) & estimate == 0] <- NA_real_
  direction[is.na(direction)] <- estimate[is.na(direction)]
  direction
}

padj_status <- function(base_mean, pvalue, padj) {
  ifelse(!is.na(padj), "tested",
    ifelse(base_mean == 0, "no_counts",
      ifelse(is.na(pvalue), "count_outlier", "independent_filtering")))
}

# dropped:   Wald results for genes outside the Wald test, or NULL
# detection: output of contrast_detection for every gene, or NULL
# influence: output of contrast_influence for every gene, or NULL
# lrt:       lrt statistic and pvalue of the genes at zero in one group, or NULL
# panel:     gene symbols of marker panels that are terms of the design
assemble_results <- function(wald, final, sym, dropped = NULL, detection = NULL, influence = NULL,
                             lrt = NULL, base_mean_cutoff = 0, panel = character()) {
  stopifnot(identical(rownames(wald), rownames(final)))
  # A shrunken result has no stat column, so only the two columns that the
  # table takes from `final` are read from it.
  columns <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
  shrunken <- c("log2FoldChange", "lfcSE")
  wald <- as.data.frame(wald)[, columns]
  lrt_ids <- character()
  if (!is.null(lrt) && nrow(lrt)) {
    lrt_ids <- rownames(lrt)
    lrt$baseMean <- as.data.frame(dropped)[lrt_ids, "baseMean"]
  }
  padj <- pooled_padj(wald, lrt, base_mean_cutoff)
  stopifnot(length(lrt_ids) > 0 || isTRUE(all.equal(unname(padj), wald$padj[!is.na(wald$padj)])))
  final <- as.data.frame(final)[, shrunken]
  dropped_ids <- character()
  if (!is.null(dropped) && nrow(dropped)) {
    dropped <- as.data.frame(dropped)[, columns]
    dropped$padj <- NA_real_
    dropped_ids <- rownames(dropped)
    if (length(lrt_ids)) {
      direction <- lrt_direction(lrt_ids, detection, dropped)
      dropped[lrt_ids, "stat"] <- direction * stats::qnorm(lrt$pvalue / 2, lower.tail = FALSE)
      dropped[lrt_ids, "pvalue"] <- lrt$pvalue
      dropped[lrt_ids, "lfcSE"] <- NA_real_
    }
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
  df$padj <- unname(padj[df$gene_id])
  df$padj_status <- padj_status(df$baseMean, df$pvalue, df$padj)
  is_lrt <- df$gene_id %in% lrt_ids
  is_dropped <- df$gene_id %in% dropped_ids & !is_lrt
  df$padj_status[is_dropped] <- "low_detection"
  df$test <- ifelse(is_lrt, "lrt", "wald")
  df$zero_in_one_group <- is_lrt
  df$lrt_pvalue <- NA_real_
  if (length(lrt_ids)) {
    df$lrt_pvalue[match(lrt_ids, df$gene_id)] <- if ("lrt_pvalue" %in% names(lrt)) lrt$lrt_pvalue else lrt$pvalue
  }
  extra <- c("test", "zero_in_one_group", "lrt_pvalue")
  if (!is.null(detection)) {
    columns <- intersect(c("n_detected_numerator", "n_detected_denominator", "detection_p"),
                         names(detection))
    df[columns] <- detection[df$gene_id, columns]
    extra <- c(extra, columns)
    if ("reason" %in% names(detection)) {
      df$zero_in_one_group <- detection[df$gene_id, "reason"] == "zero_in_one_group"
    }
  }
  if (!is.null(influence)) {
    columns <- c("max_cooks", "max_cooks_sample", "top_sample_share", "cooks_outlier")
    df[columns] <- influence[df$gene_id, columns]
    extra <- c(extra, columns)
  }
  df$gene_symbol <- sym$gene_symbol[match(df$gene_id, sym$gene_id)]
  df$gene_symbol[is.na(df$gene_symbol)] <- ""
  df$in_design_panel <- df$gene_symbol %in% panel
  extra <- c(extra, "in_design_panel")
  df <- df[order(is.na(df$padj), df$padj, -abs(df$stat)), ]
  rownames(df) <- NULL
  df[, c("gene_id", "gene_symbol", "baseMean", "log2FoldChange", "lfcSE",
         "stat", "pvalue", "padj", "log2FoldChange_unshrunk", "padj_status", extra)]
}

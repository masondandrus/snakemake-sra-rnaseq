# Refit a model with shuffled labels and count genes at adjusted p < alpha.
#
# The columns named in `factors` (the factors that contrasts use) are permuted
# together among the samples; every other column stays with its sample. A
# shuffled fit shows how many genes the model reports when those factors carry
# no information, with the same counts, covariates and rules as the real fit.
# Needs results_table.R.

shuffle_labels <- function(coldata, factors, seed) {
  set.seed(seed)
  order <- sample(nrow(coldata))
  for (column in factors) coldata[[column]] <- coldata[[column]][order]
  coldata
}

refit <- function(dds, coldata) {
  keep <- setdiff(names(coldata), c("sizeFactor", "replaceable"))
  fresh <- DESeq2::DESeqDataSetFromMatrix(DESeq2::counts(dds), coldata[, keep, drop = FALSE],
                                          DESeq2::design(dds))
  if (!is.null(DESeq2::sizeFactors(dds))) DESeq2::sizeFactors(fresh) <- DESeq2::sizeFactors(dds)
  suppressMessages(DESeq2::DESeq(fresh, quiet = TRUE))
}

count_hits <- function(dds, contrasts, min_count, fraction, alpha) {
  model <- attr(dds, "modelMatrix")
  cutoff <- qf(0.99, ncol(model), ncol(dds) - ncol(model))
  rows <- lapply(names(contrasts), function(name) {
    contrast <- unlist(contrasts[[name]])
    detection <- contrast_detection(DESeq2::counts(dds), dds[[contrast[1]]], contrast, min_count, fraction)
    influence <- contrast_influence(SummarizedExperiment::assays(dds)[["cooks"]],
                                    DESeq2::counts(dds, normalized = TRUE),
                                    dds[[contrast[1]]], contrast, cutoff)
    res <- DESeq2::results(dds[detection$keep, ], contrast = contrast, alpha = alpha)
    hits <- rownames(res)[which(res$padj < alpha)]
    data.frame(contrast = name, tested = sum(!is.na(res$padj)), hits = length(hits),
               hits_cooks_outlier = sum(influence[hits, "cooks_outlier"]),
               share_p_below_0.05 = round(mean(res$pvalue < 0.05, na.rm = TRUE), 4),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# One row per contrast and one for their sum ("all"): the real count, and how
# the shuffled counts compare with it. A failed shuffle (NA hits) is left out.
summarize_shuffles <- function(table) {
  real <- table[table$labels == "real", ]
  shuffled <- table[table$labels != "real" & !is.na(table$hits), ]
  one <- function(name, real_hits, counts) {
    data.frame(contrast = name, hits_real = real_hits, shuffles = length(counts),
               shuffles_with_any_hit = sum(counts > 0),
               shuffles_with_at_least_real = sum(counts >= real_hits),
               median_hits_shuffled = if (length(counts)) median(counts) else NA_real_,
               max_hits_shuffled = if (length(counts)) max(counts) else NA_real_,
               stringsAsFactors = FALSE)
  }
  rows <- lapply(real$contrast, function(name) {
    one(name, real$hits[real$contrast == name], shuffled$hits[shuffled$contrast == name])
  })
  totals <- tapply(shuffled$hits, shuffled$labels, sum)
  do.call(rbind, c(rows, list(one("all", sum(real$hits), as.numeric(totals)))))
}

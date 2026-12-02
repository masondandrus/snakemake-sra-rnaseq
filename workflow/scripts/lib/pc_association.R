# Principal components of a transformed expression matrix and their
# association with sample-sheet columns and library metrics.

pc_scores <- function(mat, n_top = 500, n_pc = 5) {
  variance <- apply(mat, 1, stats::var)
  top <- order(variance, decreasing = TRUE)[seq_len(min(n_top, nrow(mat)))]
  fit <- stats::prcomp(t(mat[top, , drop = FALSE]))
  k <- min(n_pc, ncol(fit$x))
  percent <- 100 * fit$sdev^2 / sum(fit$sdev^2)
  list(scores = fit$x[, seq_len(k), drop = FALSE], percent = percent[seq_len(k)])
}

usable_covariate <- function(x) {
  x <- x[!is.na(x)]
  n_values <- length(unique(x))
  if (length(x) < 4 || n_values < 2) return(FALSE)
  if (!is.numeric(x) && n_values > length(x) / 2) return(FALSE)
  TRUE
}

# One row per component and covariate. r_squared and p come from
# lm(component ~ covariate); padj is Benjamini-Hochberg across all rows.
pc_associations <- function(scores, percent, covariates) {
  rows <- list()
  for (name in names(covariates)) {
    x <- covariates[[name]]
    if (is.logical(x) || is.character(x)) x <- factor(x)
    if (!usable_covariate(x)) next
    for (j in seq_len(ncol(scores))) {
      keep <- !is.na(x)
      xj <- if (is.factor(x)) droplevels(x[keep]) else x[keep]
      fit <- summary(stats::lm(scores[keep, j] ~ xj))
      f <- fit$fstatistic
      rows[[length(rows) + 1]] <- data.frame(
        component = colnames(scores)[j],
        percent_variance = round(percent[j], 2),
        covariate = name,
        kind = if (is.numeric(x)) "numeric" else "categorical",
        n = sum(keep),
        r_squared = unname(fit$r.squared),
        p = if (is.null(f)) NA_real_ else unname(stats::pf(f[1], f[2], f[3], lower.tail = FALSE))
      )
    }
  }
  if (!length(rows)) {
    return(data.frame(component = character(), percent_variance = numeric(), covariate = character(),
                      kind = character(), n = integer(), r_squared = numeric(), p = numeric(),
                      padj = numeric()))
  }
  out <- do.call(rbind, rows)
  out$padj <- stats::p.adjust(out$p, method = "BH")
  out[order(out$p), ]
}

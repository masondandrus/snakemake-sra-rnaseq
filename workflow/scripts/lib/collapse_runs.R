# Merge the runs of one sample: the tximport list, the sample sheet and the
# library metrics. Each function returns its input unchanged when every sample
# has one run.

# txi: tximport list with gene x run matrices; samples: sample name per run.
# Counts are summed. Abundance is the mean weighted by each run's total count.
# Length is the mean weighted by the gene's count in each run; a gene without
# counts in the sample takes the weights of abundance.
# Read a table with its identifier columns as text. A sample named 01 or 1e3
# would otherwise be read as a number and no longer match its own name.
read_with_ids <- function(path, ids = c("run", "sample")) {
  header <- names(utils::read.delim(path, nrows = 0, check.names = FALSE))
  found <- intersect(ids, header)
  classes <- if (length(found)) stats::setNames(rep("character", length(found)), found) else NA
  utils::read.delim(path, stringsAsFactors = FALSE, colClasses = classes)
}

collapse_runs <- function(txi, samples) {
  stopifnot(length(samples) == ncol(txi$counts), !anyNA(samples))
  if (!anyDuplicated(samples)) return(txi)
  unknown <- setdiff(names(txi), c("abundance", "counts", "length", "countsFromAbundance"))
  if (length(unknown)) stop("collapse_runs does not handle: ", paste(unknown, collapse = ", "))

  names_out <- unique(samples)
  member <- outer(samples, names_out, "==") * 1
  totals <- colSums(txi$counts)
  group_total <- as.vector(totals %*% member)
  totals[samples %in% names_out[group_total == 0]] <- 1
  by_total <- function(mat) {
    sweep(sweep(mat, 2, totals, "*") %*% member, 2, as.vector(totals %*% member), "/")
  }

  counts <- txi$counts %*% member
  abundance <- by_total(txi$abundance)
  avg_length <- (txi$length * txi$counts) %*% member / counts
  empty <- counts == 0
  avg_length[empty] <- by_total(txi$length)[empty]

  single <- which(colSums(member) == 1)
  first <- match(names_out, samples)
  abundance[, single] <- txi$abundance[, first[single]]
  avg_length[, single] <- txi$length[, first[single]]

  dimnames(counts) <- dimnames(abundance) <- dimnames(avg_length) <- list(rownames(txi$counts), names_out)
  txi$abundance <- abundance
  txi$counts <- counts
  txi$length <- avg_length
  txi
}

run_level_columns <- function(sheet) {
  columns <- setdiff(names(sheet), c("run", "sample"))
  differs <- vapply(columns, function(column) {
    any(tapply(sheet[[column]], sheet$sample, function(v) length(unique(v)) > 1))
  }, logical(1))
  columns[differs]
}

# One row per sample. `run` holds the runs of the sample joined by ";".
# Columns whose value differs between runs of one sample are left out.
collapse_sheet <- function(sheet) {
  if (!anyDuplicated(sheet$sample)) return(sheet)
  out <- sheet[!duplicated(sheet$sample), setdiff(names(sheet), run_level_columns(sheet)), drop = FALSE]
  out$run <- vapply(out$sample, function(name) paste(sheet$run[sheet$sample == name], collapse = ";"),
                    character(1), USE.NAMES = FALSE)
  out
}

# One row per sample from a table with one row per run. `sheet` maps runs to
# samples. For a sample with several runs: columns in `summed` are added up,
# other numeric columns are averaged with `weight` as the weight, and text
# columns take the value of the run with the largest weight. A value that one
# run lacks is NA for the sample; so is every average when a weight is missing.
collapse_metrics <- function(metrics, sheet, summed = c("read_pairs", "mapped_fragments"),
                             weight = "read_pairs") {
  metrics$sample <- sheet$sample[match(metrics$run, sheet$run)]
  metrics <- metrics[!is.na(metrics$sample), , drop = FALSE]
  out <- metrics[!duplicated(metrics$sample), , drop = FALSE]
  for (name in unique(metrics$sample[duplicated(metrics$sample)])) {
    rows <- metrics[metrics$sample == name, , drop = FALSE]
    i <- match(name, out$sample)
    w <- if (weight %in% names(rows)) as.numeric(rows[[weight]]) else rep(NA_real_, nrow(rows))
    weighted <- !anyNA(w) && sum(w) > 0
    for (column in setdiff(names(rows), c("run", "sample"))) {
      x <- rows[[column]]
      out[[column]][i] <- if (column %in% summed && is.numeric(x)) {
        sum(as.numeric(x))
      } else if (!weighted) {
        NA
      } else if (is.numeric(x)) {
        sum(x * w) / sum(w)
      } else {
        x[which.max(w)]
      }
    }
    out$run[i] <- paste(rows$run, collapse = ";")
  }
  out
}

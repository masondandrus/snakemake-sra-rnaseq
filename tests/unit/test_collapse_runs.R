source(file.path(lib_dir, "collapse_runs.R"))

import <- function() {
  genes <- paste0("g", 1:4)
  runs <- c("r1", "r2", "r3", "r4")
  counts <- matrix(c(10, 0, 30, 0,
                     30, 0, 10, 5,
                     7, 0, 3, 0,
                     20, 0, 60, 20), nrow = 4, dimnames = list(genes, runs))
  abundance <- matrix(c(100, 0, 300, 600,
                        300, 0, 100, 600,
                        70, 0, 30, 900,
                        200, 0, 600, 200), nrow = 4, dimnames = list(genes, runs))
  len <- matrix(c(1000, 800, 500, 400,
                  2000, 900, 700, 400,
                  1500, 850, 600, 400,
                  1000, 800, 500, 400), nrow = 4, dimnames = list(genes, runs))
  list(abundance = abundance, counts = counts, length = len, countsFromAbundance = "lengthScaledTPM")
}

test_that("one run per sample returns the import unchanged", {
  txi <- import()
  expect_identical(collapse_runs(txi, c("a", "b", "c", "d")), txi)
})

test_that("runs of one sample are summed and averaged", {
  txi <- import()
  out <- collapse_runs(txi, c("a", "b", "a", "c"))
  expect_equal(names(out), names(txi))
  expect_equal(out$countsFromAbundance, "lengthScaledTPM")
  for (part in c("counts", "abundance", "length")) {
    expect_equal(dimnames(out[[part]]), list(paste0("g", 1:4), c("a", "b", "c")))
  }
  expect_equal(unname(out$counts[, "a"]), c(17, 0, 33, 0))
  expect_equal(unname(out$abundance[, "a"]),
               as.vector((txi$abundance[, "r1"] * 40 + txi$abundance[, "r3"] * 10) / 50))
  expect_equal(unname(out$length["g1", "a"]), (1000 * 10 + 1500 * 7) / 17)
  expect_equal(unname(out$length["g3", "a"]), (500 * 30 + 600 * 3) / 33)
  expect_equal(unname(out$length["g2", "a"]), (800 * 40 + 850 * 10) / 50)
  expect_equal(unname(out$length["g4", "a"]), 400)
})

test_that("a sample with one run keeps its values exactly beside a merged sample", {
  txi <- import()
  out <- collapse_runs(txi, c("a", "b", "a", "c"))
  for (part in c("counts", "abundance", "length")) {
    expect_identical(unname(out[[part]][, "b"]), unname(txi[[part]][, "r2"]))
    expect_identical(unname(out[[part]][, "c"]), unname(txi[[part]][, "r4"]))
  }
})

test_that("merged abundance keeps its total and merged counts keep theirs", {
  set.seed(2)
  genes <- 50
  counts <- matrix(rpois(genes * 5, 200), genes, dimnames = list(paste0("g", seq_len(genes)), paste0("r", 1:5)))
  abundance <- sweep(counts, 2, colSums(counts), "/") * 1e6
  txi <- list(abundance = abundance, counts = counts + 0, length = counts * 0 + 1300,
              countsFromAbundance = "lengthScaledTPM")
  out <- collapse_runs(txi, c("x", "y", "y", "z", "x"))
  expect_equal(colnames(out$counts), c("x", "y", "z"))
  expect_equal(unname(colSums(out$abundance)), rep(1e6, 3))
  expect_equal(sum(out$counts), sum(counts))
  expect_equal(unname(out$counts[, "x"]), unname(counts[, "r1"] + counts[, "r5"]))
  pooled <- (counts[, "r2"] + counts[, "r3"]) / sum(counts[, c("r2", "r3")]) * 1e6
  expect_equal(unname(out$abundance[, "y"]), unname(pooled))
  expect_equal(unname(out$length), matrix(1300, genes, 3))
})

test_that("an element that the function does not know stops it", {
  txi <- import()
  txi$variance <- txi$counts
  expect_error(collapse_runs(txi, c("a", "a", "b", "c")), "variance")
  expect_identical(collapse_runs(txi, c("a", "b", "c", "d")), txi)
})

test_that("DESeq2 builds the same object from merged runs as from the summed counts", {
  skip_if_not_installed("DESeq2")
  set.seed(3)
  genes <- 30
  counts <- matrix(rpois(genes * 8, 150) + 0, genes, dimnames = list(paste0("g", seq_len(genes)), paste0("r", 1:8)))
  txi <- list(abundance = sweep(counts, 2, colSums(counts), "/") * 1e6, counts = counts,
              length = counts * 0 + 1300, countsFromAbundance = "lengthScaledTPM")
  samples <- c("s1", "s1", "s2", "s3", "s4", "s4", "s5", "s6")
  merged <- collapse_runs(txi, samples)
  coldata <- data.frame(group = factor(rep(c("a", "b"), each = 3)), row.names = paste0("s", 1:6))
  dds <- suppressMessages(DESeq2::DESeqDataSetFromTximport(merged, coldata, ~ group))
  expect_equal(colnames(dds), rownames(coldata))
  expected <- t(rowsum(t(counts), samples))
  storage.mode(expected) <- "integer"
  expect_equal(DESeq2::counts(dds), expected)
  expect_false("avgTxLength" %in% SummarizedExperiment::assayNames(dds))
})

sheet <- function() {
  data.frame(run = c("SRR1", "SRR2", "SRR3", "SRR4"), sample = c("a", "b", "a", "c"),
             group = c("x", "y", "x", "y"), dose = c(1, 2, 1, 3), spots = c(10, 20, 30, 40),
             note = c(NA, "n", "late", "n"), library_layout = "PAIRED", stringsAsFactors = FALSE)
}

test_that("a sample sheet with one run per sample is returned unchanged", {
  one <- sheet()[c(1, 2, 4), ]
  expect_identical(collapse_sheet(one), one)
})

test_that("the sample sheet gets one row per sample without the run-level columns", {
  expect_equal(run_level_columns(sheet()), c("spots", "note"))
  out <- collapse_sheet(sheet())
  expect_equal(out$sample, c("a", "b", "c"))
  expect_equal(out$run, c("SRR1;SRR3", "SRR2", "SRR4"))
  expect_equal(names(out), c("run", "sample", "group", "dose", "library_layout"))
  expect_equal(out$dose, c(1, 2, 3))
})

metrics <- function() {
  data.frame(run = c("SRR1", "SRR2", "SRR3", "SRR4"), sample = c("a", "b", "a", "c"),
             read_pairs = c(100L, 400L, 300L, 250L), mapping_rate = c(0.8, 0.7, 0.6, 0.9),
             mapped_fragments = c(80L, 280L, 180L, 225L), insert_size_peak = NA,
             library_type = c("ISR", "ISR", "IU", "ISR"), top_gene = c("Actb", "Ttr", "Malat1", "Actb"),
             stringsAsFactors = FALSE)
}

test_that("metrics of a table with one run per sample are returned unchanged", {
  one <- metrics()[c(1, 2, 4), ]
  expect_identical(collapse_metrics(one, sheet()[c(1, 2, 4), ]), one)
  expect_true(is.integer(collapse_metrics(one, sheet()[c(1, 2, 4), ])$read_pairs))
})

test_that("metrics are summed, averaged by read pairs, or taken from the largest run", {
  out <- collapse_metrics(metrics(), sheet())
  expect_equal(out$sample, c("a", "b", "c"))
  expect_equal(out$run, c("SRR1;SRR3", "SRR2", "SRR4"))
  expect_equal(out$read_pairs, c(400, 400, 250))
  expect_equal(out$mapped_fragments, c(260, 280, 225))
  expect_equal(out$mapping_rate, c((0.8 * 100 + 0.6 * 300) / 400, 0.7, 0.9))
  expect_equal(out$library_type, c("IU", "ISR", "ISR"))
  expect_equal(out$top_gene, c("Malat1", "Ttr", "Actb"))
  expect_true(all(is.na(out$insert_size_peak)))
  expect_identical(out$mapping_rate[2:3], metrics()$mapping_rate[c(2, 4)])
})

test_that("the sample sheet decides which runs form a sample", {
  table <- metrics()
  table$sample <- c("w", "x", "y", "z")
  out <- collapse_metrics(table, sheet()[1:3, ])
  expect_equal(out$sample, c("a", "b"))
  expect_equal(out$read_pairs, c(400, 400))
})

test_that("a value that one run lacks is missing for the sample", {
  table <- metrics()
  table$mapping_rate[3] <- NA
  table$mapped_fragments[3] <- NA
  out <- collapse_metrics(table, sheet())
  expect_true(is.na(out$mapping_rate[1]) && is.na(out$mapped_fragments[1]))
  expect_equal(out$read_pairs[1], 400)
  expect_equal(out$mapping_rate[2:3], c(0.7, 0.9))

  table <- metrics()
  table$read_pairs[1] <- NA
  out <- collapse_metrics(table, sheet())
  expect_true(is.na(out$read_pairs[1]) && is.na(out$mapping_rate[1]) && is.na(out$top_gene[1]))
  expect_equal(out$mapped_fragments[1], 260)
  expect_equal(out$top_gene[2:3], c("Ttr", "Actb"))
})

test_that("identifier columns are read as text", {
  path <- tempfile(fileext = ".tsv")
  writeLines(c("run\tsample\tkept_fraction", "SRR1\t01\t0.9", "SRR2\t1e3\t0.8", "SRR3\t7\t0.7"), path)
  table <- read_with_ids(path)
  expect_identical(table$sample, c("01", "1e3", "7"))
  expect_true(is.numeric(table$kept_fraction))
  plain <- tempfile(fileext = ".tsv")
  writeLines(c("gene\tvalue", "a\t1"), plain)
  expect_identical(read_with_ids(plain)$value, 1L)
})

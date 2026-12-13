source(file.path(lib_dir, "results_table.R"))
source(file.path(lib_dir, "contrast_test.R"))

three_groups <- function(seed = 1) {
  set.seed(seed)
  dds <- DESeq2::makeExampleDESeqDataSet(n = 300, m = 24, betaSD = 0)
  coldata <- data.frame(group = factor(rep(c("A", "B", "C"), each = 8)), score = rnorm(24),
                        row.names = colnames(dds))
  counts <- DESeq2::counts(dds)
  storage.mode(counts) <- "integer"
  expressed <- c(60L, 45L, 80L, 52L, 71L, 66L, 49L, 58L)
  counts[1, ] <- c(55L, 61L, 70L, 44L, 58L, 63L, 51L, 66L, rep(0L, 8), expressed)
  counts[2, ] <- c(55L, 61L, 70L, 44L, 58L, 63L, 51L, 66L, expressed, rep(0L, 8))
  list(counts = counts, coldata = coldata)
}

test_that("the likelihood ratio test equals a test of the two levels merged", {
  skip_if_not_installed("DESeq2")
  suppressPackageStartupMessages(library(DESeq2))
  x <- three_groups()
  dds <- DESeq(DESeqDataSetFromMatrix(x$counts, x$coldata, ~ score + group), quiet = TRUE)
  contrast <- c("group", "B", "C")
  ours <- contrast_lrt(dds[1:2, ], contrast)
  dds$merged <- factor(ifelse(dds$group == "A", "A", "BC"))
  full <- model.matrix(~ score + group, as.data.frame(colData(dds)))
  reduced <- model.matrix(~ score + merged, as.data.frame(colData(dds)))
  reference <- results(nbinomLRT(dds[1:2, ], full = full, reduced = reduced, quiet = TRUE),
                       independentFiltering = FALSE, cooksCutoff = FALSE)
  expect_equal(ours$lrt, reference$stat, tolerance = 1e-6)
  expect_equal(ours$pvalue, reference$pvalue, tolerance = 1e-6)
  expect_true(all(ours$lrt > 50))

  tested <- test_contrast(dds, contrast, min_count = 10, fraction = 0.75, alpha = 0.05)
  expect_equal(sort(rownames(tested$lrt)), c("gene1", "gene2"))
  expect_equal(tested$lrt$pvalue, rep(2 / choose(16, 8), 2))
  expect_true(all(tested$lrt$lrt_pvalue < 1e-10))
  out <- assemble_results(tested$wald, tested$wald, data.frame(gene_id = character(), gene_symbol = character()),
                          dropped = tested$dropped, detection = tested$detection, lrt = tested$lrt,
                          base_mean_cutoff = tested$base_mean_cutoff)
  rows <- out[match(c("gene1", "gene2"), out$gene_id), ]
  expect_true(rows$stat[1] < 0 && rows$stat[2] > 0)
  expect_equal(abs(rows$stat), rep(qnorm(1 / choose(16, 8), lower.tail = FALSE), 2))
  expect_equal(rows$lrt_pvalue, tested$lrt[c("gene1", "gene2"), "lrt_pvalue"])
})

test_that("a design without an intercept stops the likelihood ratio test", {
  skip_if_not_installed("DESeq2")
  suppressPackageStartupMessages(library(DESeq2))
  x <- three_groups()
  dds <- DESeq(DESeqDataSetFromMatrix(x$counts, x$coldata, ~ 0 + group + score), quiet = TRUE)
  expect_error(contrast_lrt(dds[1:2, ], c("group", "B", "C")), "intercept")
})

test_that("no baseMean cutoff applies when DESeq2 filtered nothing", {
  expect_equal(filter_cutoff(list(filterTheta = 0, filterThreshold = c("0%" = 47.3))), 0)
  expect_equal(filter_cutoff(list(filterTheta = 0.2, filterThreshold = c("20%" = 3.5))), 3.5)
  expect_equal(filter_cutoff(list()), 0)

  skip_if_not_installed("DESeq2")
  suppressPackageStartupMessages(library(DESeq2))
  set.seed(11)
  base <- makeExampleDESeqDataSet(n = 600, m = 24, betaSD = 0, interceptMean = 7, interceptSD = 0.5)
  counts <- counts(base)
  storage.mode(counts) <- "integer"
  counts[1, ] <- c(rep(0L, 8), 12L, 14L, 11L, 13L, 12L, 15L, 11L, 12L, rep(0L, 8))
  coldata <- data.frame(group = factor(rep(c("a", "b", "c"), each = 8)), row.names = colnames(counts))
  dds <- DESeq(DESeqDataSetFromMatrix(counts, coldata, ~ group), quiet = TRUE)
  tested <- test_contrast(dds, c("group", "b", "a"), 10, 0.75, 0.05)
  expect_equal(S4Vectors::metadata(tested$wald)$filterTheta, 0)
  expect_true(as.data.frame(tested$dropped)["gene1", "baseMean"] < min(tested$wald$baseMean))
  expect_equal(tested$base_mean_cutoff, 0)
  out <- assemble_results(tested$wald, tested$wald, data.frame(gene_id = character(), gene_symbol = character()),
                          dropped = tested$dropped, detection = tested$detection, lrt = tested$lrt,
                          base_mean_cutoff = tested$base_mean_cutoff)
  row <- out[out$gene_id == "gene1", ]
  expect_equal(row$padj_status, "tested")
  expect_false(is.na(row$padj))
})

test_that("a contrast in which no gene passes the detection rule stops with its name", {
  skip_if_not_installed("DESeq2")
  suppressPackageStartupMessages(library(DESeq2))
  x <- three_groups()
  dds <- DESeq(DESeqDataSetFromMatrix(x$counts, x$coldata, ~ group), quiet = TRUE)
  expect_error(test_contrast(dds, c("group", "B", "C"), min_count = 1e6, fraction = 0.75, alpha = 0.05),
               "no gene passes the detection rule for the contrast B against C")
})

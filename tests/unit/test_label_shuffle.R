source(file.path(lib_dir, "results_table.R"))
source(file.path(lib_dir, "contrast_test.R"))
source(file.path(lib_dir, "label_shuffle.R"))

test_that("labels move among the samples of the two groups only", {
  coldata <- data.frame(group = factor(rep(c("a", "b", "c"), each = 6)), sex = rep(c("f", "m"), 9),
                        score = seq_len(18), row.names = paste0("s", 1:18))
  out <- shuffle_within(coldata, c("group", "b", "a"), seed = 3)
  expect_equal(out$score, coldata$score)
  expect_equal(out$sex, coldata$sex)
  expect_equal(rownames(out), rownames(coldata))
  expect_equal(as.character(out$group[13:18]), rep("c", 6))
  expect_equal(sort(as.character(out$group[1:12])), sort(as.character(coldata$group[1:12])))
  expect_equal(levels(out$group), levels(coldata$group))
  expect_false(identical(out$group, coldata$group))
  expect_identical(out, shuffle_within(coldata, c("group", "b", "a"), seed = 3))
  expect_false(identical(out, shuffle_within(coldata, c("group", "b", "a"), seed = 4)))
})

test_that("the summary compares shuffled counts with the real count", {
  table <- data.frame(
    labels = rep(c("real", "shuffle1", "shuffle2", "shuffle3", "shuffle4"), each = 2),
    contrast = rep(c("x", "y"), 5),
    hits = c(5, 0, 0, 0, 7, 1, 2, 0, NA, NA)
  )
  s <- summarize_shuffles(table)
  expect_equal(s$contrast, c("x", "y"))
  expect_equal(s$hits_real, c(5, 0))
  expect_equal(s$shuffles, c(3, 3))
  expect_equal(s$shuffles_failed, c(1, 1))
  expect_equal(s$shuffles_with_any_hit, c(2, 1))
  expect_equal(s$shuffles_with_at_least_real, c(1, 3))
  expect_equal(s$share_at_least_real, c(0.5, 1))
  expect_equal(s$median_hits_shuffled, c(2, 0))
  expect_equal(s$max_hits_shuffled, c(7, 1))
})

test_that("a refit with the real labels gives the counts of the first fit", {
  skip_if_not_installed("DESeq2")
  suppressPackageStartupMessages(library(DESeq2))
  set.seed(8)
  dds <- makeExampleDESeqDataSet(n = 300, m = 12, betaSD = 1)
  dds$score <- rnorm(12)
  design(dds) <- ~ score + condition
  dds <- DESeq(dds, quiet = TRUE)
  contrast <- c("condition", "B", "A")
  real <- count_hits(dds, "b_vs_a", contrast, min_count = 10, fraction = 0.75, alpha = 0.05)
  expect_true(real$hits > 20)
  again <- count_hits(refit(dds, as.data.frame(colData(dds))), "b_vs_a", contrast, 10, 0.75, 0.05)
  expect_equal(again$hits, real$hits)
  shuffled <- count_hits(refit(dds, shuffle_within(as.data.frame(colData(dds)), contrast, seed = 1)),
                         "b_vs_a", contrast, 10, 0.75, 0.05)
  expect_true(shuffled$hits < real$hits / 2)
})

test_that("a gene at zero in one group gets a likelihood ratio test and joins the adjustment", {
  skip_if_not_installed("DESeq2")
  suppressPackageStartupMessages(library(DESeq2))
  set.seed(5)
  dds <- makeExampleDESeqDataSet(n = 400, m = 16, betaSD = 0)
  dds$score <- rnorm(16)
  m <- counts(dds)
  storage.mode(m) <- "integer"
  m[1, ] <- c(rep(0L, 8), 60L, 45L, 80L, 52L, 71L, 66L, 49L, 58L)
  m[2, ] <- c(rep(0L, 8), 12L, 0L, 0L, 15L, 0L, 0L, 11L, 0L)
  dds <- DESeqDataSetFromMatrix(m, colData(dds), ~ score + condition)
  dds <- DESeq(dds, quiet = TRUE)
  contrast <- c("condition", "B", "A")
  tested <- test_contrast(dds, contrast, min_count = 10, fraction = 0.75, alpha = 0.05)
  expect_equal(tested$detection[c("gene1", "gene2"), "reason"], c("zero_in_one_group", "low_detection"))
  expect_equal(rownames(tested$lrt), "gene1")
  expect_true(tested$lrt$lrt_pvalue < 1e-6)
  expect_equal(tested$lrt$pvalue, tested$detection["gene1", "detection_p"])
  expect_equal(tested$lrt$pvalue, 2 / choose(16, 8))
  padj <- contrast_padj(tested)
  expect_true("gene1" %in% names(padj))
  expect_false("gene2" %in% names(padj))
  wald_only <- tested$wald$padj[!is.na(tested$wald$padj)]
  expect_equal(length(padj), length(wald_only) + 1)
  out <- assemble_results(tested$wald, tested$wald, data.frame(gene_id = character(), gene_symbol = character()),
                          dropped = tested$dropped, detection = tested$detection, lrt = tested$lrt,
                          base_mean_cutoff = tested$base_mean_cutoff)
  row <- out[out$gene_id == "gene1", ]
  expect_equal(row$test, "lrt")
  expect_true(row$zero_in_one_group && row$padj_status == "tested" && row$stat > 0)
  expect_equal(row$padj, padj[["gene1"]])
  expect_equal(out$padj_status[out$gene_id == "gene2"], "low_detection")
  expect_equal(nrow(out), nrow(dds))
})

test_that("a contrast with no fitted shuffle gets no share", {
  table <- data.frame(
    labels = c("real", "shuffle1", "shuffle2"),
    contrast = "x",
    hits = c(3, NA, NA)
  )
  s <- summarize_shuffles(table)
  expect_equal(s$shuffles, 0)
  expect_equal(s$shuffles_failed, 2)
  expect_true(is.na(s$share_at_least_real))
  expect_true(is.na(s$max_hits_shuffled))
})

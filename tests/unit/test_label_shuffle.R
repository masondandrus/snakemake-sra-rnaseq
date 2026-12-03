source(file.path(lib_dir, "results_table.R"))
source(file.path(lib_dir, "label_shuffle.R"))

test_that("the contrast factors move together and other columns stay", {
  coldata <- data.frame(group = rep(c("a", "b"), each = 6), sex = rep(c("f", "m"), 6),
                        score = seq_len(12), row.names = paste0("s", 1:12))
  coldata$pair <- paste(coldata$group, coldata$sex)
  out <- shuffle_labels(coldata, c("group", "sex"), seed = 3)
  expect_equal(out$score, coldata$score)
  expect_equal(rownames(out), rownames(coldata))
  expect_equal(sort(paste(out$group, out$sex)), sort(coldata$pair))
  expect_false(identical(out$group, coldata$group))
  expect_identical(out, shuffle_labels(coldata, c("group", "sex"), seed = 3))
  expect_false(identical(out, shuffle_labels(coldata, c("group", "sex"), seed = 4)))
})

test_that("the summary compares shuffled counts with the real count", {
  table <- data.frame(
    labels = rep(c("real", "shuffle1", "shuffle2", "shuffle3", "shuffle4"), each = 2),
    contrast = rep(c("x", "y"), 5),
    hits = c(5, 0, 0, 0, 7, 1, 2, 0, NA, NA)
  )
  s <- summarize_shuffles(table)
  expect_equal(s$contrast, c("x", "y", "all"))
  expect_equal(s$hits_real, c(5, 0, 5))
  expect_equal(s$shuffles, c(3, 3, 3))
  expect_equal(s$shuffles_with_any_hit, c(2, 1, 2))
  expect_equal(s$shuffles_with_at_least_real, c(1, 3, 1))
  expect_equal(s$median_hits_shuffled, c(2, 0, 2))
  expect_equal(s$max_hits_shuffled, c(7, 1, 8))
})

test_that("a refit with the real labels gives the counts of the first fit", {
  skip_if_not_installed("DESeq2")
  suppressPackageStartupMessages(library(DESeq2))
  set.seed(8)
  dds <- makeExampleDESeqDataSet(n = 300, m = 12, betaSD = 1)
  dds$score <- rnorm(12)
  design(dds) <- ~ score + condition
  dds <- DESeq(dds, quiet = TRUE)
  contrasts <- list(b_vs_a = c("condition", "B", "A"))
  real <- count_hits(dds, contrasts, min_count = 10, fraction = 0.75, alpha = 0.05)
  expect_true(real$hits > 20)
  again <- count_hits(refit(dds, as.data.frame(colData(dds))), contrasts, 10, 0.75, 0.05)
  expect_equal(again$hits, real$hits)
  shuffled <- count_hits(refit(dds, shuffle_labels(as.data.frame(colData(dds)), "condition", seed = 1)),
                         contrasts, 10, 0.75, 0.05)
  expect_true(shuffled$hits < real$hits / 2)
})

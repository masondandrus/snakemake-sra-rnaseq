source(file.path(lib_dir, "results_table.R"))

make <- function() {
  wald <- data.frame(
    baseMean = c(100, 5, 300, 0),
    log2FoldChange = c(2, 0.5, -4, NA),
    lfcSE = c(0.2, 1, 0.5, NA),
    stat = c(10, 0.5, -8, NA),
    pvalue = c(1e-20, 0.6, NA, NA),
    padj = c(1e-18, NA, NA, NA),
    row.names = c("g1", "g2", "g3", "g4")
  )
  final <- wald
  final$log2FoldChange <- c(1.8, 0.1, -3, NA)
  sym <- data.frame(gene_id = c("g1", "g2", "g3"), gene_symbol = c("A", "B", "C"))
  list(wald = wald, final = final, sym = sym)
}

test_that("every modeled gene keeps its row", {
  x <- make()
  out <- assemble_results(x$wald, x$final, x$sym)
  expect_equal(nrow(out), 4)
  expect_setequal(out$gene_id, c("g1", "g2", "g3", "g4"))
})

test_that("the reason for a missing adjusted p-value is recorded", {
  x <- make()
  out <- assemble_results(x$wald, x$final, x$sym)
  status <- setNames(out$padj_status, out$gene_id)
  expect_equal(unname(status["g1"]), "tested")
  expect_equal(unname(status["g2"]), "independent_filtering")
  expect_equal(unname(status["g3"]), "count_outlier")
  expect_equal(unname(status["g4"]), "no_counts")
})

test_that("the Wald statistic and both fold changes are kept", {
  x <- make()
  out <- assemble_results(x$wald, x$final, x$sym)
  g1 <- out[out$gene_id == "g1", ]
  expect_equal(g1$stat, 10)
  expect_equal(g1$log2FoldChange, 1.8)
  expect_equal(g1$log2FoldChange_unshrunk, 2)
})

test_that("tested genes sort first and a gene without a symbol gets an empty one", {
  x <- make()
  out <- assemble_results(x$wald, x$final, x$sym)
  expect_equal(out$gene_id[1], "g1")
  expect_equal(out$gene_symbol[out$gene_id == "g4"], "")
})

test_that("the detection rule counts samples of the two groups only", {
  group <- rep(c("a", "b", "c"), times = c(8, 8, 8))
  counts <- rbind(
    scattered = c(50, 60, 0, 0, 0, 0, 0, 0, rep(0, 8), rep(40, 8)),
    half_of_b = c(rep(0, 8), 30, 30, 30, 30, 0, 0, 0, 0, rep(0, 8)),
    all_of_a = c(rep(25, 8), rep(0, 8), rep(0, 8)),
    low = c(rep(9, 8), rep(9, 8), rep(9, 8))
  )
  d <- contrast_detection(counts, group, c("g", "a", "b"), min_count = 10, fraction = 0.75)
  expect_equal(d$n_required, rep(6, 4))
  expect_equal(d$n_detected_numerator, c(2, 0, 8, 0))
  expect_equal(d$n_detected_denominator, c(0, 4, 0, 0))
  expect_equal(d$keep, c(FALSE, FALSE, FALSE, FALSE))
  expect_equal(d$reason, c("low_detection", "low_detection", "zero_in_one_group", "low_detection"))
  both <- rbind(counts, in_both = c(rep(25, 8), rep(12, 8), rep(0, 8)))
  expect_equal(contrast_detection(both, group, c("g", "a", "b"), 10, 0.75)["in_both", "keep"], TRUE)
  expect_true(all(contrast_detection(counts, group, c("g", "a", "b"), 10, 0)$keep))
})

test_that("a gene left out by the detection rule keeps its row and its reason", {
  x <- make()
  dropped <- data.frame(baseMean = 20, log2FoldChange = -23, lfcSE = 4, stat = -5.3,
                        pvalue = 1e-7, padj = 1e-4, row.names = "g5")
  detection <- data.frame(n_detected_numerator = c(8, 8, 8, 0, 0), n_detected_denominator = c(8, 8, 8, 0, 4),
                          reason = c("", "", "", "", "low_detection"),
                          row.names = c("g1", "g2", "g3", "g4", "g5"))
  out <- assemble_results(x$wald, x$final, x$sym, dropped = dropped, detection = detection)
  expect_equal(nrow(out), 5)
  row <- out[out$gene_id == "g5", ]
  expect_equal(row$padj_status, "low_detection")
  expect_true(is.na(row$padj) && is.na(row$log2FoldChange))
  expect_equal(row$pvalue, 1e-7)
  expect_equal(row$log2FoldChange_unshrunk, -23)
  expect_equal(row$n_detected_denominator, 4)
  expect_equal(out$padj_status[out$gene_id == "g1"], "tested")
})

test_that("a shrunken result without a stat column is accepted", {
  x <- make()
  shrunken <- x$final[, c("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
  dropped <- data.frame(baseMean = 20, log2FoldChange = -23, lfcSE = 4, stat = -5.3,
                        pvalue = 1e-7, padj = 1e-4, row.names = "g5")
  out <- assemble_results(x$wald, shrunken, x$sym, dropped = dropped)
  expect_equal(nrow(out), 5)
  expect_equal(out$log2FoldChange[out$gene_id == "g1"], 1.8)
  expect_equal(out$stat[out$gene_id == "g1"], 10)
  expect_true(is.na(out$log2FoldChange[out$gene_id == "g5"]))
  expect_equal(out$stat[out$gene_id == "g5"], -5.3)
})

test_that("a gene with zero counts in one group is marked as such", {
  x <- make()
  dropped <- data.frame(baseMean = 30, log2FoldChange = 25, lfcSE = 2, stat = 11,
                        pvalue = 1e-28, padj = 1e-24, row.names = "g6")
  detection <- data.frame(n_detected_numerator = c(8, 8, 8, 0, 8), n_detected_denominator = c(8, 8, 8, 0, 0),
                          reason = c("", "", "", "", "zero_in_one_group"),
                          row.names = c("g1", "g2", "g3", "g4", "g6"))
  out <- assemble_results(x$wald, x$final, x$sym, dropped = dropped, detection = detection)
  row <- out[out$gene_id == "g6", ]
  expect_equal(row$padj_status, "zero_in_one_group")
  expect_true(is.na(row$padj))
  expect_equal(row$n_detected_numerator, 8)
})

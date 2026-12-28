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
  expect_equal(d$zero_group, c("denominator", "numerator", "denominator", ""))
  expect_equal(d$detection_p[3], fisher.test(matrix(c(8, 0, 0, 8), 2))$p.value)
  expect_true(all(is.na(d$detection_p[-3])))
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
  lrt <- data.frame(lrt = 9, pvalue = 0.0027, row.names = "g6")
  out <- assemble_results(x$wald, x$final, x$sym, dropped = dropped, detection = detection, lrt = lrt)
  row <- out[out$gene_id == "g6", ]
  expect_equal(row$padj_status, "tested")
  expect_equal(row$test, "lrt")
  expect_true(row$zero_in_one_group)
  expect_equal(row$stat, qnorm(0.0027 / 2, lower.tail = FALSE))
  expect_equal(row$lrt_pvalue, 0.0027)
  expect_true(all(is.na(out$lrt_pvalue[out$gene_id != "g6"])))
  expect_equal(row$pvalue, 0.0027)
  expect_true(is.na(row$lfcSE) && is.na(row$log2FoldChange))
  expect_equal(row$log2FoldChange_unshrunk, 25)
  expect_equal(row$n_detected_numerator, 8)
  tested <- out[!is.na(out$padj), ]
  expect_equal(tested$padj, p.adjust(tested$pvalue, "BH"))
  expect_equal(sum(out$zero_in_one_group), 1)
  filtered <- assemble_results(x$wald, x$final, x$sym, dropped = dropped, detection = detection, lrt = lrt,
                               base_mean_cutoff = 100)
  expect_equal(filtered$padj_status[filtered$gene_id == "g6"], "independent_filtering")
})

test_that("the influence columns name the sample that carries a gene", {
  group <- rep(c("a", "b", "c"), each = 4)
  samples <- paste0("s", 1:12)
  normalized <- matrix(20, nrow = 3, ncol = 12, dimnames = list(c("even", "spike", "empty"), samples))
  normalized["spike", "s6"] <- 2000
  normalized["empty", ] <- 0
  cooks <- matrix(0.1, nrow = 3, ncol = 12, dimnames = dimnames(normalized))
  cooks["spike", "s6"] <- 12
  cooks["even", "s11"] <- 50
  cooks["empty", ] <- NA
  out <- contrast_influence(cooks, normalized, group, c("g", "b", "a"), cutoff = 3)
  expect_equal(out["spike", "max_cooks"], 12)
  expect_equal(out["spike", "max_cooks_sample"], "s6")
  expect_equal(out["spike", "top_sample_share"], 2000 / (2000 + 7 * 20))
  expect_true(out["spike", "cooks_outlier"])
  expect_equal(out["even", "max_cooks"], 0.1)
  expect_false(out["even", "cooks_outlier"])
  expect_equal(out["even", "top_sample_share"], 1 / 8)
  expect_true(is.na(out["empty", "max_cooks"]) && is.na(out["empty", "max_cooks_sample"]))
  expect_true(is.na(out["empty", "top_sample_share"]))
  expect_false(out["empty", "cooks_outlier"])
  none <- contrast_influence(NULL, normalized, group, c("g", "b", "a"), cutoff = 3)
  expect_true(all(is.na(none$max_cooks)) && !any(none$cooks_outlier))
  expect_equal(none["spike", "top_sample_share"], 2000 / (2000 + 7 * 20))
})

test_that("the influence columns reach the table for every gene", {
  x <- make()
  influence <- data.frame(max_cooks = c(0.1, 0.2, 9, NA), max_cooks_sample = c("s1", "s2", "s3", NA),
                          top_sample_share = c(0.1, 0.2, 0.9, NA), cooks_outlier = c(FALSE, FALSE, TRUE, FALSE),
                          row.names = c("g1", "g2", "g3", "g4"), stringsAsFactors = FALSE)
  out <- assemble_results(x$wald, x$final, x$sym, influence = influence)
  expect_equal(tail(names(out), 5), c("max_cooks", "max_cooks_sample", "top_sample_share", "cooks_outlier", "in_design_panel"))
  expect_true(all(c("test", "zero_in_one_group", "lrt_pvalue") %in% names(out)))
  expect_equal(out$max_cooks_sample[out$gene_id == "g3"], "s3")
  expect_true(out$cooks_outlier[out$gene_id == "g3"])
  expect_equal(nrow(out), 4)
})

test_that("a gene absent from one group gets an exact p-value for its detection pattern", {
  group <- rep(c("big", "small"), times = c(11, 7))
  counts <- rbind(
    eight_of_eleven = c(rep(30, 8), rep(0, 3), rep(0, 7)),
    six_of_seven = c(rep(0, 11), rep(30, 6), 0),
    five_of_seven = c(rep(0, 11), rep(30, 5), 0, 0),
    low_but_present = c(rep(30, 8), rep(0, 3), 1, rep(0, 6))
  )
  d <- contrast_detection(counts, group, c("g", "big", "small"), min_count = 10, fraction = 0.75)
  expect_equal(d$reason, c("zero_in_one_group", "zero_in_one_group", "low_detection", ""))
  expect_equal(d$detection_p[1], fisher.test(matrix(c(8, 3, 0, 7), 2))$p.value)
  expect_equal(d$detection_p[2], fisher.test(matrix(c(0, 11, 6, 1), 2))$p.value)
  expect_true(all(is.na(d$detection_p[3:4])))
  off <- contrast_detection(counts, group, c("g", "big", "small"), min_count = 10, fraction = 0)
  expect_true(all(off$keep) && all(is.na(off$detection_p)))
})

test_that("genes of a marker panel in the design are flagged", {
  x <- make()
  out <- assemble_results(x$wald, x$final, x$sym, panel = c("A", "Z"))
  expect_equal(out$in_design_panel[match(c("g1", "g2", "g3", "g4"), out$gene_id)], c(TRUE, FALSE, FALSE, FALSE))
  expect_false(any(assemble_results(x$wald, x$final, x$sym)$in_design_panel))
  expect_true(all(out$test == "wald") && !any(out$zero_in_one_group))
})

test_that("the adjustment pools both tests and applies the baseMean cutoff", {
  wald <- data.frame(pvalue = c(0.001, 0.02, 0.5, 0.9), padj = c(0.004, 0.04, 0.67, NA),
                     row.names = paste0("w", 1:4))
  expect_equal(unname(pooled_padj(wald)), p.adjust(c(0.001, 0.02, 0.5), "BH"))
  lrt <- data.frame(pvalue = c(0.0005, 0.03, NA), baseMean = c(40, 2, 40), row.names = paste0("l", 1:3))
  both <- pooled_padj(wald, lrt, base_mean_cutoff = 5)
  expect_equal(names(both), c("w1", "w2", "w3", "l1"))
  expect_equal(unname(both), p.adjust(c(0.001, 0.02, 0.5, 0.0005), "BH"))
})

test_that("the group at zero gives the direction of a likelihood ratio gene", {
  x <- make()
  dropped <- data.frame(baseMean = c(30, 30, 30), log2FoldChange = c(NA, 0, 4), lfcSE = 2, stat = 11,
                        pvalue = 1e-28, padj = 1e-24, row.names = c("down", "up", "unknown"))
  lrt <- data.frame(lrt = 9, pvalue = c(0.0027, 0.0027, 0.0027), row.names = c("down", "up", "unknown"))
  detection <- data.frame(n_detected_numerator = c(0, 8, 8), n_detected_denominator = c(8, 0, 0),
                          reason = "zero_in_one_group", zero_group = c("numerator", "denominator", "denominator"),
                          row.names = c("down", "up", "unknown"))
  quantile <- qnorm(0.0027 / 2, lower.tail = FALSE)
  out <- assemble_results(x$wald, x$final, x$sym, dropped = dropped, detection = detection, lrt = lrt)
  expect_equal(out$stat[match(c("down", "up", "unknown"), out$gene_id)], c(-quantile, quantile, quantile))

  # Without the detection table the Wald estimate gives the sign, and a gene
  # with no estimate gets no statistic.
  bare <- assemble_results(x$wald, x$final, x$sym, dropped = dropped, lrt = lrt)
  expect_true(all(is.na(bare$stat[match(c("down", "up"), bare$gene_id)])))
  expect_equal(bare$stat[bare$gene_id == "unknown"], quantile)
  expect_equal(bare$pvalue[match(c("down", "up"), bare$gene_id)], c(0.0027, 0.0027))
})

source(file.path(lib_dir, "pc_association.R"))

simulate <- function() {
  set.seed(11)
  n <- 24
  batch <- rep(c("a", "b"), each = n / 2)
  group <- rep(c("x", "y"), times = n / 2)
  mat <- matrix(rnorm(600 * n), nrow = 600)
  mat[1:200, batch == "b"] <- mat[1:200, batch == "b"] + 3
  colnames(mat) <- paste0("s", seq_len(n))
  list(mat = mat, covariates = data.frame(
    batch = batch, group = group, depth = rnorm(n), id = paste0("s", seq_len(n)),
    constant = "same", insert = ifelse(batch == "b", 165, 124) + rnorm(n),
    stringsAsFactors = FALSE))
}

test_that("components come back with their share of variance", {
  s <- simulate()
  pcs <- pc_scores(s$mat, n_top = 300, n_pc = 4)
  expect_equal(dim(pcs$scores), c(24, 4))
  expect_true(pcs$percent[1] > pcs$percent[2])
  expect_equal(rownames(pcs$scores), colnames(s$mat))
})

test_that("a batch that shifts many genes is found on the first component", {
  s <- simulate()
  pcs <- pc_scores(s$mat, n_top = 300)
  table <- pc_associations(pcs$scores, pcs$percent, s$covariates)
  top <- table[1, ]
  expect_equal(top$component, "PC1")
  expect_true(top$covariate %in% c("batch", "insert"))
  expect_gt(top$r_squared, 0.9)
  expect_lt(top$padj, 1e-6)
  group_pc1 <- table[table$covariate == "group" & table$component == "PC1", ]
  expect_lt(group_pc1$r_squared, 0.2)
})

test_that("identifiers and constant columns are left out", {
  s <- simulate()
  pcs <- pc_scores(s$mat)
  table <- pc_associations(pcs$scores, pcs$percent, s$covariates)
  expect_false(any(c("id", "constant") %in% table$covariate))
  expect_setequal(unique(table$covariate), c("batch", "group", "depth", "insert"))
  expect_true(all(table$padj >= table$p))
})

test_that("no usable covariate gives an empty table with the same columns", {
  s <- simulate()
  pcs <- pc_scores(s$mat)
  table <- pc_associations(pcs$scores, pcs$percent, s$covariates[, c("id", "constant")])
  expect_equal(nrow(table), 0)
  expect_true("padj" %in% names(table))
})

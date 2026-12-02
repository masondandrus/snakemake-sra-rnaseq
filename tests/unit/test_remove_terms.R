source(file.path(lib_dir, "remove_terms.R"))

simulate <- function() {
  set.seed(4)
  n <- 24
  coldata <- data.frame(group = factor(rep(c("a", "b", "c"), each = 8)),
                        batch = factor(rep(c("x", "y"), times = 12)),
                        score = rnorm(n))
  coldata$score <- coldata$score + 0.8 * (coldata$group == "b")
  genes <- 40
  effect_group <- rnorm(genes)
  effect_score <- rnorm(genes, sd = 2)
  effect_batch <- rnorm(genes)
  mat <- 8 + outer(effect_group, as.numeric(coldata$group == "b")) +
    outer(effect_score, coldata$score) + outer(effect_batch, as.numeric(coldata$batch == "y")) +
    matrix(rnorm(genes * n, sd = 0.3), genes, n)
  dimnames(mat) <- list(paste0("g", seq_len(genes)), paste0("s", seq_len(n)))
  list(mat = mat, coldata = coldata)
}

test_that("terms that no contrast uses are the ones removed", {
  expect_equal(removed_terms(~ score + batch + group, "group"), c("score", "batch"))
  expect_equal(removed_terms(~ batch + group, c("group", "batch")), character())
  expect_equal(removed_terms(~ group, "group"), character())
  expect_equal(removed_terms(~ score + group + group:batch, "group"), "score")
})

test_that("a design without such terms returns the matrix unchanged", {
  x <- simulate()
  expect_identical(remove_terms(x$mat, x$coldata, ~ group, "group"), x$mat)
})

test_that("the removed terms leave no trace and the kept term keeps its effect", {
  x <- simulate()
  design <- ~ score + batch + group
  out <- remove_terms(x$mat, x$coldata, design, "group")
  expect_equal(dim(out), dim(x$mat))
  expect_equal(rowMeans(out), rowMeans(x$mat))
  model <- model.matrix(design, x$coldata)
  before <- qr.solve(model, t(x$mat))
  after <- qr.solve(model, t(out))
  expect_true(max(abs(after[c("score", "batchy"), ])) < 1e-8)
  expect_equal(after[c("groupb", "groupc"), ], before[c("groupb", "groupc"), ])
  expect_true(max(abs(cor(t(x$mat), x$coldata$score))) > 0.9)
  residual_score <- resid(lm(score ~ group, x$coldata))
  expect_true(max(abs(cor(t(out), residual_score))) < 0.5)
})

test_that("the result matches limma::removeBatchEffect", {
  skip_if_not_installed("limma")
  x <- simulate()
  out <- remove_terms(x$mat, x$coldata, ~ score + batch + group, "group")
  reference <- limma::removeBatchEffect(x$mat, batch = x$coldata$batch, covariates = x$coldata$score,
                                        design = model.matrix(~ group, x$coldata))
  expect_equal(out - rowMeans(out), reference - rowMeans(reference))
})

test_that("a design that is not of full rank stops", {
  x <- simulate()
  x$coldata$copy <- x$coldata$score
  expect_error(remove_terms(x$mat, x$coldata, ~ score + copy + group, "group"), "full rank")
})

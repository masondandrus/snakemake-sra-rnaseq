source(file.path(lib_dir, "column_types.R"))

sheet <- function() {
  data.frame(sample = paste0("s", 1:6), dose = c("0.5", "1.0", "0.5", "1.0", "0.5", "1.0"),
             batch = c("1", "2", "3", "1", "2", "3"), spots = c("10", "20", "30", "40", "50", "60"),
             sex = c("F", "F", "F", "F", "F", "F"), site = c("a", "b", "a", "b", "a", "b"),
             score = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6), stringsAsFactors = FALSE)
}

test_that("a contrast factor of numbers keeps the spelling of its levels", {
  out <- set_column_types(sheet(), categorical = "dose")
  expect_true(is.factor(out$dose))
  expect_equal(levels(out$dose), c("0.5", "1.0"))
})

test_that("declared and undeclared columns get their types", {
  out <- set_column_types(sheet(), categorical = c("dose", "batch"), continuous = "spots")
  expect_equal(levels(out$batch), c("1", "2", "3"))
  expect_true(is.numeric(out$spots) && is.numeric(out$score))
  expect_equal(out$spots, c(10, 20, 30, 40, 50, 60))
  expect_true(is.factor(out$site) && is.factor(out$sex))
  expect_equal(levels(out$sex), "F")
  expect_true(is.numeric(set_column_types(sheet())$batch))
})

test_that("a column declared continuous must hold numbers", {
  expect_error(set_column_types(sheet(), continuous = "site"), "declares site continuous")
  expect_error(set_column_types(sheet(), categorical = "batch", continuous = "batch"), "declares batch continuous")
})

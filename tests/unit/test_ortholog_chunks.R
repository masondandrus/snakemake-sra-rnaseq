source(file.path(lib_dir, "ortholog_chunks.R"))

answer <- function(g) data.frame(input = g, ortholog_ensg = paste0("H", g), stringsAsFactors = FALSE)

test_that("chunks are fetched and joined", {
  out <- fetch_in_chunks(as.character(1:25), answer, size = 10)
  expect_equal(nrow(out$table), 25)
  expect_equal(out$n_chunks, 3)
  expect_equal(out$n_chunks_without_orthologs, 0)
})

test_that("an empty answer is asked for a second time", {
  calls <- 0
  flaky <- function(g) {
    calls <<- calls + 1
    if (calls == 1) NULL else answer(g)
  }
  out <- fetch_in_chunks(as.character(1:10), flaky, size = 10)
  expect_equal(nrow(out$table), 10)
  expect_equal(calls, 2)
})

test_that("a full chunk without orthologs next to chunks with them stops the job", {
  second_fails <- function(g) if ("11" %in% g) NULL else answer(g)
  expect_error(fetch_in_chunks(as.character(1:30), second_fails, size = 10, min_full = 10),
               "failed request")
})

test_that("a small last chunk may be empty and is counted", {
  tail_empty <- function(g) if ("21" %in% g) NULL else answer(g)
  out <- fetch_in_chunks(as.character(1:23), tail_empty, size = 10, min_full = 10)
  expect_equal(nrow(out$table), 20)
  expect_equal(out$n_chunks_without_orthologs, 1)
})

test_that("no ortholog at all returns an empty result for the caller to report", {
  out <- fetch_in_chunks(as.character(1:30), function(g) NULL, size = 10, min_full = 10)
  expect_null(out$table)
  expect_equal(out$n_chunks_without_orthologs, 3)
})

test_that("a request that raises an error stops the job", {
  expect_error(fetch_in_chunks(as.character(1:5), function(g) stop("Bad request, response code 500")),
               "Bad request")
})

source(file.path(lib_dir, "gene_sets.R"))

write_lines <- function(lines, ext) {
  path <- tempfile(fileext = ext)
  writeLines(lines, path)
  path
}

test_that("a table gives one list of sets per collection, in file order", {
  path <- write_lines(c("collection\tgene_set\tgene_symbol",
                        "second\tS2\tB", "second\tS2\tA", "first\tS1\tC", "second\tS3\tA"), ".tsv")
  sets <- read_gene_sets(path)
  expect_equal(names(sets), c("second", "first"))
  expect_equal(sets$second, list(S2 = c("B", "A"), S3 = "A"))
  expect_equal(sets$first, list(S1 = "C"))
})

test_that("repeated rows, blank symbols and surrounding spaces are removed", {
  path <- write_lines(c("gene_symbol\tcollection\tgene_set\tnote",
                        " A \tc\ts\tx", "A\tc\ts\ty", "\tc\ts\tz", "NA\tc\ts\t"), ".tsv")
  expect_equal(read_gene_sets(path), list(c = list(s = c("A", "NA"))))
})

test_that("a GMT file gives one collection named after the file", {
  path <- file.path(tempdir(), "frozen_sets.gmt")
  writeLines(c("SET_A\thttp://example.org/a\tG1\tG2\tG3", "", "SET_B\tna\tG2"), path)
  sets <- read_gene_sets(path)
  expect_equal(names(sets), "frozen_sets")
  expect_equal(sets$frozen_sets, list(SET_A = c("G1", "G2", "G3"), SET_B = "G2"))
})

test_that("a file that cannot give a gene set stops with the reason", {
  expect_error(read_gene_sets(write_lines(c("collection\tset\tgene_symbol", "c\ts\tA"), ".tsv")),
               "lacks the column\\(s\\): gene_set")
  expect_error(read_gene_sets(write_lines("collection\tgene_set\tgene_symbol", ".tsv")),
               "holds no gene set")
  expect_error(read_gene_sets(write_lines(c("SET_A\tdescription\tG1", "SET_B\tdescription"), ".gmt")),
               "line\\(s\\) 2 hold fewer than three")
  expect_error(read_gene_sets(write_lines(c("collection\tgene_set\tgene_symbol", "\ts\tA"), ".tsv")),
               "no collection or no set name")
})

test_that("the gene sets of the read-level fixture hold the planted genes", {
  fixture <- file.path(lib_dir, "..", "..", "..", "tests", "reads", "data")
  sets <- read_gene_sets(file.path(fixture, "gene_sets.tsv"))
  truth <- read.delim(file.path(fixture, "truth.tsv"), stringsAsFactors = FALSE)
  expect_equal(names(sets), c("planted", "background"))
  expect_setequal(sets$planted$PLANTED_UP, truth$gene_symbol[truth$role == "up"])
  expect_setequal(sets$planted$PLANTED_DOWN, truth$gene_symbol[truth$role == "down"])
  expect_equal(unname(lengths(sets$background)), c(12L, 12L, 12L))
  expect_true(all(unlist(sets$background) %in% truth$gene_symbol[truth$role == "background"]))
})

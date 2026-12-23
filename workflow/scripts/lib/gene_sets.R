# Gene sets from a file, in the form that fgsea takes as `pathways`.
#
# A file that ends in .gmt holds one set per line: set name, description and
# gene symbols, separated by tabs. All of its sets form one collection, named
# after the file. Any other file is a tab-separated table with the columns
# collection, gene_set and gene_symbol, one row per gene of a set.
#
# Returns a named list of collections. Each collection is a named list of
# character vectors, one vector of gene symbols per set.

read_gene_sets <- function(path) {
  if (grepl("\\.gmt(\\.gz)?$", path, ignore.case = TRUE)) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]
    fields <- strsplit(lines, "\t", fixed = TRUE)
    short <- vapply(fields, length, integer(1)) < 3
    if (any(short)) {
      stop(path, ": line(s) ", paste(which(short), collapse = ", "),
           " hold fewer than three tab-separated fields (set name, description, gene symbols)")
    }
    table <- data.frame(
      collection = sub("\\.gmt(\\.gz)?$", "", basename(path), ignore.case = TRUE),
      gene_set = rep(vapply(fields, `[`, character(1), 1), lengths(fields) - 2),
      gene_symbol = unlist(lapply(fields, function(f) f[-(1:2)])),
      stringsAsFactors = FALSE
    )
  } else {
    table <- utils::read.delim(path, colClasses = "character", na.strings = character(),
                               quote = "", stringsAsFactors = FALSE)
    absent <- setdiff(c("collection", "gene_set", "gene_symbol"), names(table))
    if (length(absent)) {
      stop(path, " lacks the column(s): ", paste(absent, collapse = ", "))
    }
    table <- table[, c("collection", "gene_set", "gene_symbol")]
  }
  table[] <- lapply(table, trimws)
  table <- unique(table[nzchar(table$gene_symbol), , drop = FALSE])
  if (!nrow(table)) stop(path, " holds no gene set")
  unnamed <- !nzchar(table$collection) | !nzchar(table$gene_set)
  if (any(unnamed)) stop(path, ": ", sum(unnamed), " row(s) have no collection or no set name")
  in_order <- function(x) factor(x, levels = unique(x))
  lapply(split(table, in_order(table$collection)), function(part) {
    lapply(split(part$gene_symbol, in_order(part$gene_set)), as.character)
  })
}

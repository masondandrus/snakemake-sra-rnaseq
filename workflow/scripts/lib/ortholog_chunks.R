# Fetch orthologs in chunks of genes.
#
# `fetch` takes a vector of gene identifiers and returns a data frame, or NULL
# when the service has no ortholog for any of them. A request that fails
# raises an error inside `fetch` and stops the job. An empty answer is asked
# for a second time. A chunk of `min_full` genes or more that still has no
# ortholog, next to chunks that have them, is treated as a failed request: the
# job stops, because the table would otherwise lack those genes without a
# trace. Smaller chunks may be empty and are counted.
fetch_in_chunks <- function(genes, fetch, size = 5000, min_full = 1000) {
  chunks <- split(genes, ceiling(seq_along(genes) / size))
  answers <- lapply(chunks, function(g) {
    for (attempt in 1:2) {
      r <- fetch(g)
      if (!is.null(r) && nrow(r) > 0) return(r)
    }
    NULL
  })
  empty <- vapply(answers, is.null, logical(1))
  suspect <- empty & lengths(chunks) >= min_full
  if (any(suspect) && !all(empty)) {
    stop("the ortholog service returned nothing for ", sum(suspect), " of ", length(chunks),
         " chunks of genes (", sum(lengths(chunks)[suspect]), " genes), and orthologs for the others. ",
         "This is a failed request. Run the rule again.")
  }
  list(table = do.call(rbind, answers[!empty]), n_chunks = length(chunks),
       n_chunks_without_orthologs = sum(empty))
}

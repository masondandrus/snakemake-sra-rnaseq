# Remove the design terms that no contrast uses from an expression matrix.
#
# The full design is fitted to every gene, and the fitted contribution of the
# removed terms is subtracted. Terms that hold a contrast factor stay in the
# model, so their effect on a gene is kept. The removed columns are centered,
# so each gene keeps its mean. For main-effect terms this gives the same
# values as limma::removeBatchEffect with the kept terms as its design.
#
# mat:       genes by samples
# coldata:   data frame with one row per sample, in the order of mat's columns
# design:    the analysis design, a formula
# protected: names of the variables that a contrast uses
removed_terms <- function(design, protected) {
  labels <- attr(terms(design), "term.labels")
  labels[!vapply(labels, function(label) {
    any(all.vars(as.formula(paste("~", label))) %in% protected)
  }, logical(1))]
}

remove_terms <- function(mat, coldata, design, protected) {
  remove <- removed_terms(design, protected)
  if (!length(remove)) return(mat)
  model <- model.matrix(design, coldata)
  stopifnot(nrow(model) == ncol(mat))
  labels <- attr(terms(design), "term.labels")
  columns <- which(attr(model, "assign") %in% match(remove, labels))
  if (qr(model)$rank < ncol(model)) stop("the design matrix is not of full rank")
  beta <- qr.solve(model, t(mat))
  nuisance <- scale(model[, columns, drop = FALSE], center = TRUE, scale = FALSE)
  mat - t(nuisance %*% beta[columns, , drop = FALSE])
}

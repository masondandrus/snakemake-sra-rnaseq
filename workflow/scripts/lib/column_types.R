# Set the type of each column of the column data. The sample sheet is read as
# text so that a level keeps its spelling ("1.0" stays "1.0"). A text column
# becomes a number only when every value is one and nothing declares it
# categorical; every other text column and every categorical column becomes a
# factor. A column declared continuous must end up numeric.
set_column_types <- function(coldata, categorical = character(), continuous = character()) {
  for (column in names(coldata)) {
    x <- coldata[[column]]
    if (is.character(x) && !column %in% categorical) {
      converted <- utils::type.convert(x, as.is = TRUE)
      if (is.numeric(converted)) x <- converted
    }
    if (is.character(x) || is.logical(x) || column %in% categorical) x <- factor(x)
    coldata[[column]] <- x
  }
  not_numeric <- continuous[!vapply(continuous, function(column) is.numeric(coldata[[column]]), logical(1))]
  if (length(not_numeric)) {
    stop("numeric_columns declares ", paste(not_numeric, collapse = ", "),
         " continuous, and the column holds values that are not numbers")
  }
  coldata
}

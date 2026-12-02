# Refit the analysis with shuffled labels, several times, and compare the
# number of genes at adjusted p < alpha with the number under the real labels.

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "output")
sink(log, type = "message")

suppressPackageStartupMessages(library(DESeq2))
source(file.path(snakemake@scriptdir, "lib", "results_table.R"))
source(file.path(snakemake@scriptdir, "lib", "label_shuffle.R"))

dds <- readRDS(snakemake@input[["dds"]])
contrasts <- snakemake@params[["contrasts"]]
factors <- unlist(snakemake@params[["factors"]])
n <- as.integer(snakemake@params[["shuffles"]])
alpha <- as.numeric(snakemake@params[["alpha"]])
min_count <- as.integer(snakemake@params[["min_count"]])
fraction <- as.numeric(snakemake@params[["detection"]])
cat("shuffles:", n, " factors shuffled:", paste(factors, collapse = ", "), "\n")

coldata <- as.data.frame(colData(dds))
one <- function(i) {
  out <- tryCatch({
    fit <- refit(dds, shuffle_labels(coldata, factors, seed = i))
    count_hits(fit, contrasts, min_count, fraction, alpha)
  }, error = function(e) {
    data.frame(contrast = names(contrasts), tested = NA, hits = NA, hits_cooks_outlier = NA,
               share_p_below_0.05 = NA, note = conditionMessage(e), stringsAsFactors = FALSE)
  })
  if (!"note" %in% names(out)) out$note <- ""
  cbind(labels = paste0("shuffle", i), out)
}

real <- cbind(labels = "real", count_hits(dds, contrasts, min_count, fraction, alpha), note = "")
shuffled <- parallel::mclapply(seq_len(n), one, mc.cores = max(1, as.integer(snakemake@threads)))
failed <- vapply(shuffled, function(x) inherits(x, "try-error") || is.null(x), logical(1))
if (any(failed)) stop("shuffles that returned nothing: ", paste(which(failed), collapse = ", "))
table <- rbind(real, do.call(rbind, shuffled))
write.table(table, snakemake@output[["tsv"]], sep = "\t", quote = FALSE, row.names = FALSE)

summary <- summarize_shuffles(table)
write.table(summary, snakemake@output[["summary"]], sep = "\t", quote = FALSE, row.names = FALSE)
cat("shuffles that could not be fitted:", length(unique(table$labels[is.na(table$hits)])), "\n")
print(summary, row.names = FALSE)
sessionInfo()

# For each contrast, refit the analysis with the labels of its two groups
# shuffled, several times, and compare the number of genes at adjusted
# p < alpha with the number under the real labels.

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "output")
sink(log, type = "message")

suppressPackageStartupMessages(library(DESeq2))
source(file.path(snakemake@scriptdir, "lib", "results_table.R"))
source(file.path(snakemake@scriptdir, "lib", "contrast_test.R"))
source(file.path(snakemake@scriptdir, "lib", "label_shuffle.R"))

dds <- readRDS(snakemake@input[["dds"]])
contrasts <- snakemake@params[["contrasts"]]
n <- as.integer(snakemake@params[["shuffles"]])
alpha <- as.numeric(snakemake@params[["alpha"]])
min_count <- as.integer(snakemake@params[["min_count"]])
fraction <- as.numeric(snakemake@params[["detection"]])
cat("shuffles per contrast:", n, " contrasts:", paste(names(contrasts), collapse = ", "), "\n")

coldata <- as.data.frame(colData(dds))
jobs <- expand.grid(shuffle = seq_len(n), contrast = names(contrasts), stringsAsFactors = FALSE)
one <- function(k) {
  name <- jobs$contrast[k]
  i <- jobs$shuffle[k]
  contrast <- unlist(contrasts[[name]])
  out <- tryCatch({
    fit <- refit(dds, shuffle_within(coldata, contrast, seed = i))
    count_hits(fit, name, contrast, min_count, fraction, alpha)
  }, error = function(e) {
    data.frame(contrast = name, tested = NA, hits = NA, hits_cooks_outlier = NA,
               share_p_below_0.05 = NA, note = conditionMessage(e), stringsAsFactors = FALSE)
  })
  if (!"note" %in% names(out)) out$note <- ""
  cbind(labels = paste0("shuffle", i), out)
}

real <- do.call(rbind, lapply(names(contrasts), function(name) {
  cbind(labels = "real", count_hits(dds, name, contrasts[[name]], min_count, fraction, alpha), note = "")
}))
shuffled <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = max(1, as.integer(snakemake@threads)))
failed <- vapply(shuffled, function(x) inherits(x, "try-error") || is.null(x), logical(1))
if (any(failed)) stop("shuffles that returned nothing: ", paste(which(failed), collapse = ", "))
table <- rbind(real, do.call(rbind, shuffled))
write.table(table, snakemake@output[["tsv"]], sep = "\t", quote = FALSE, row.names = FALSE)

summary <- summarize_shuffles(table)
summary$arrangements <- vapply(summary$contrast, function(name) {
  contrast <- unlist(contrasts[[name]])
  sizes <- table(as.character(coldata[[contrast[1]]]))[contrast[2:3]]
  choose(sum(sizes), sizes[[1]])
}, numeric(1))
write.table(summary, snakemake@output[["summary"]], sep = "\t", quote = FALSE, row.names = FALSE)
cat("refits that failed:", sum(is.na(table$hits)), "\n")
print(summary, row.names = FALSE)
sessionInfo()

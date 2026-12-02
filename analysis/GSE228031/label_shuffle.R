#!/usr/bin/env Rscript
# Refit one region's model with the group labels shuffled among its libraries
# and count the genes at adjusted p < 0.05 in each of the study's four
# contrasts. Covariates stay with their libraries. The counts give the number
# of genes that the model reports when group carries no information.
#
# Rscript label_shuffle.R --tables DIR --region BLA --design "~ group" \
#   --shuffles 10 --seed 1 --out FILE
#
# DIR holds <region>_gene_counts.tsv.gz, <region>_marker_scores.tsv,
# samples.tsv and library_metrics.tsv, as the workflow writes them.

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
given <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
  i <- match(paste0("--", name), given)
  if (is.na(i)) {
    if (is.null(default)) stop("missing --", name)
    return(default)
  }
  given[i + 1]
}
tables <- option("tables")
region <- option("region")
design <- as.formula(option("design"))
shuffles <- as.integer(option("shuffles", "10"))
seed <- as.integer(option("seed"))
out <- option("out")
if (file.exists(out)) stop("refusing to overwrite ", out)

repo <- normalizePath(file.path(dirname(script), "..", ".."))
source(file.path(repo, "workflow", "scripts", "lib", "results_table.R"))

counts <- read.delim(gzfile(file.path(tables, paste0(region, "_gene_counts.tsv.gz"))),
                     row.names = 1, check.names = FALSE)
sheet <- read.delim(file.path(tables, "samples.tsv"), stringsAsFactors = FALSE)
metrics <- read.delim(file.path(tables, "library_metrics.tsv"), stringsAsFactors = FALSE)
markers <- read.delim(file.path(tables, paste0(region, "_marker_scores.tsv")), stringsAsFactors = FALSE)
coldata <- sheet[match(colnames(counts), sheet$sample), c("run", "sample", "group")]
numeric_metrics <- names(metrics)[vapply(metrics, is.numeric, logical(1))]
coldata <- cbind(coldata, metrics[match(coldata$run, metrics$run), numeric_metrics],
                 markers[match(coldata$sample, markers$sample), -1])
rownames(coldata) <- coldata$sample

m <- round(as.matrix(counts))
m <- m[rowSums(m >= 10) >= 7, ]
contrasts <- list(c("group", "H24", "S24"), c("group", "SH", "SS"),
                  c("group", "HS", "SS"), c("group", "HH", "SS"))

fit <- function(labels, name) {
  coldata$group <- factor(labels)
  dds <- DESeq(DESeqDataSetFromMatrix(m, coldata, design), quiet = TRUE)
  model <- attr(dds, "modelMatrix")
  cutoff <- qf(0.99, ncol(model), ncol(dds) - ncol(model))
  do.call(rbind, lapply(contrasts, function(contrast) {
    detection <- contrast_detection(counts(dds), dds$group, contrast, 10, 0.75)
    influence <- contrast_influence(assays(dds)[["cooks"]], counts(dds, normalized = TRUE),
                                    dds$group, contrast, cutoff)
    res <- results(dds[detection$keep, ], contrast = contrast, alpha = 0.05)
    hits <- rownames(res)[which(res$padj < 0.05)]
    every <- results(dds, contrast = contrast, alpha = 0.05)
    every_hits <- rownames(every)[which(every$padj < 0.05)]
    data.frame(
      region = region,
      design = paste(deparse(design), collapse = ""),
      labels = name,
      contrast = paste0(contrast[2], "_vs_", contrast[3]),
      tested = sum(detection$keep),
      hits = length(hits),
      hits_cooks_outlier = sum(influence[hits, "cooks_outlier"]),
      share_p_below_0.05 = round(mean(res$pvalue < 0.05, na.rm = TRUE), 4),
      hits_without_detection_rules = length(every_hits),
      of_these_zero_in_one_group = sum(detection[every_hits, "reason"] == "zero_in_one_group")
    )
  }))
}

original <- as.character(coldata$group)
rows <- list(fit(original, "real"))
set.seed(seed)
for (i in seq_len(shuffles)) {
  rows[[length(rows) + 1]] <- fit(sample(original), paste0("shuffle", i))
  message(region, " shuffle ", i, " of ", shuffles)
}
write.table(do.call(rbind, rows), out, sep = "\t", quote = FALSE, row.names = FALSE)

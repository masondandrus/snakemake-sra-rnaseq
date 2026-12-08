#!/usr/bin/env Rscript
# Sensitivity of the adjusted GSE228031 models, and the likelihood ratio test
# against the Wald test, on the count tables that the workflow wrote.
#
# Rscript sensitivity.R --tables DIR --lib <repository>/workflow/scripts/lib --out DIR
#
# Variants: without the library that maps at 49.4%; a factor for the ten
# libraries with kept_fraction above 0.95 in place of kept_fraction; without
# those ten libraries.

suppressPackageStartupMessages(library(DESeq2))
given <- commandArgs(trailingOnly = TRUE)
option <- function(name) {
  i <- match(paste0("--", name), given)
  if (is.na(i)) stop("missing --", name)
  given[i + 1]
}
tables <- option("tables"); lib <- option("lib"); out <- option("out")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
for (f in c("results_table.R", "contrast_test.R")) source(file.path(lib, f))

designs <- list(BLA = "~ choroid_plexus + striatal_spiny_neuron + kept_fraction + group",
                NAc = "~ cortical_excitatory + kept_fraction + group")
contrasts <- list(H24_vs_S24 = c("group", "H24", "S24"), SH_vs_SS = c("group", "SH", "SS"),
                  HS_vs_SS = c("group", "HS", "SS"), HH_vs_SS = c("group", "HH", "SS"))
symbols <- read.delim(gzfile(file.path(tables, "tx2gene.tsv.gz")), stringsAsFactors = FALSE)
symbols <- symbols[!duplicated(symbols$gene_id), ]

build <- function(region) {
  counts <- read.delim(gzfile(file.path(tables, paste0(region, "_gene_counts.tsv.gz"))), row.names = 1, check.names = FALSE)
  sheet <- read.delim(file.path(tables, "samples.tsv"), stringsAsFactors = FALSE)
  metrics <- read.delim(file.path(tables, "library_metrics.tsv"), stringsAsFactors = FALSE)
  markers <- read.delim(file.path(tables, paste0(region, "_marker_scores.tsv")), stringsAsFactors = FALSE)
  coldata <- sheet[match(colnames(counts), sheet$sample), ]
  coldata <- cbind(coldata, kept_fraction = metrics$kept_fraction[match(coldata$run, metrics$run)],
                   markers[match(coldata$sample, markers$sample), -1])
  rownames(coldata) <- coldata$sample
  coldata$group <- factor(coldata$group)
  coldata$technical_group <- factor(ifelse(coldata$kept_fraction > 0.95, "yes", "no"))
  m <- round(as.matrix(counts))
  DESeqDataSetFromMatrix(m[rowSums(m >= 10) >= 7, ], coldata, as.formula(designs[[region]]))
}
tests <- function(dds) lapply(contrasts, function(k) {
  tested <- test_contrast(dds, k, 10, 0.75, 0.05)
  list(padj = contrast_padj(tested), stat = setNames(tested$wald$stat, rownames(tested$wald)),
       pvalue = setNames(tested$wald$pvalue, rownames(tested$wald)), tested = tested)
})

sensitivity <- list(); comparison <- list()
for (region in names(designs)) {
  raw <- build(region)
  base_fit <- DESeq(raw, quiet = TRUE)
  base <- tests(base_fit)
  variants <- list()
  if (region == "BLA") variants$without_BLA_H24_m45 <- raw[, colnames(raw) != "BLA_H24_m45"]
  swapped <- raw
  design(swapped) <- as.formula(sub("kept_fraction", "technical_group", designs[[region]]))
  variants$technical_group_factor <- swapped
  variants$without_technical_group <- raw[, raw$technical_group == "no"]
  for (variant in names(variants)) {
    new <- tests(DESeq(variants[[variant]], quiet = TRUE))
    for (k in names(contrasts)) {
      a <- base[[k]]; b <- new[[k]]
      shared <- intersect(names(a$stat), names(b$stat))
      hits_a <- names(a$padj)[a$padj < 0.05]; hits_b <- names(b$padj)[b$padj < 0.05]
      sensitivity[[length(sensitivity) + 1]] <- data.frame(
        region = region, variant = variant, contrast = k, libraries = ncol(variants[[variant]]),
        hits_base = length(hits_a), hits_variant = length(hits_b), hits_shared = length(intersect(hits_a, hits_b)),
        spearman_wald_statistic = round(cor(a$stat[shared], b$stat[shared], method = "spearman", use = "complete.obs"), 3),
        share_p_below_0.05 = round(mean(b$pvalue < 0.05, na.rm = TRUE), 3))
    }
  }
  for (k in names(contrasts)) {
    tested <- base[[k]]$tested
    lrt <- contrast_lrt(base_fit, contrasts[[k]])
    detection <- tested$detection
    on_off <- rownames(detection)[detection$reason == "zero_in_one_group"]
    hits <- names(base[[k]]$padj)[base[[k]]$padj < 0.05]
    genes <- union(hits, on_off)
    if (!length(genes)) next
    wald_all <- results(base_fit, contrast = contrasts[[k]], independentFiltering = FALSE, cooksCutoff = FALSE)
    comparison[[length(comparison) + 1]] <- data.frame(
      region = region, contrast = k, gene = symbols$gene_symbol[match(genes, symbols$gene_id)],
      zero_in_one_group = genes %in% on_off,
      detected_numerator = detection[genes, "n_detected_numerator"],
      detected_denominator = detection[genes, "n_detected_denominator"],
      wald_p = signif(wald_all[genes, "pvalue"], 3), lrt_p = signif(lrt[genes, "pvalue"], 3),
      padj = signif(base[[k]]$padj[genes], 3))
  }
}
write.table(do.call(rbind, sensitivity), file.path(out, "sensitivity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, comparison), file.path(out, "lrt_against_wald.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

#!/usr/bin/env Rscript
# Which adjustment term accounts for the 84 amygdala genes of heroin against
# saline at 24 hours, and whether the shuffled refits with long gene lists are
# the shuffles that split the libraries by choroid plexus score.
#
# Rscript adjustment_terms.R --tables DIR --lib <repository>/workflow/scripts/lib \
#   --shuffles <repository>/analysis/GSE228031/results --out DIR [--cores 2]
#
# --tables holds BLA_gene_counts.tsv.gz, BLA_marker_scores.tsv, samples.tsv,
# library_metrics.tsv and tx2gene.tsv.gz, as the workflow writes them.
# --shuffles holds v1.1_label_shuffle_BLA.tsv and
# v1.1_label_shuffle_BLA_adjusted.tsv, the workflow's 100 shuffled refits.
#
# Writes to --out:
#   adjustment_terms.tsv                 one row per model, eight models
#   adjustment_terms_genes.tsv           the genes of the group-only model under each model
#   shuffles_and_marker_difference.tsv   one row per shuffle
#   marker_difference_exact.tsv          every split of the 18 libraries, per term

suppressPackageStartupMessages({
  library(DESeq2)
  library(parallel)
})
given <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
  i <- match(paste0("--", name), given)
  if (is.na(i)) {
    if (is.null(default)) stop("missing --", name)
    return(default)
  }
  given[i + 1]
}
tables <- option("tables"); lib <- option("lib"); shuffle_dir <- option("shuffles"); out <- option("out")
cores <- as.integer(option("cores", "2"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
for (f in c("results_table.R", "contrast_test.R", "label_shuffle.R")) source(file.path(lib, f))

contrast <- c("group", "H24", "S24")
terms <- c(choroid = "choroid_plexus", striatal = "striatal_spiny_neuron", kept = "kept_fraction")
designs <- c(
  group_only = "~ group",
  choroid = "~ choroid_plexus + group",
  striatal = "~ striatal_spiny_neuron + group",
  kept = "~ kept_fraction + group",
  choroid_striatal = "~ choroid_plexus + striatal_spiny_neuron + group",
  choroid_kept = "~ choroid_plexus + kept_fraction + group",
  striatal_kept = "~ striatal_spiny_neuron + kept_fraction + group",
  all_three = "~ choroid_plexus + striatal_spiny_neuron + kept_fraction + group")
panel <- c("Ttr", "Folr1", "Prlr", "Kl", "Clic6", "Kcnj13", "Enpp2", "Slc4a5", "Otx2")

x <- read.delim(gzfile(file.path(tables, "BLA_gene_counts.tsv.gz")), check.names = FALSE)
counts <- as.matrix(x[, -1]); rownames(counts) <- x$gene_id
sheet <- read.delim(file.path(tables, "samples.tsv"), colClasses = "character")
metrics <- read.delim(file.path(tables, "library_metrics.tsv"), stringsAsFactors = FALSE)
markers <- read.delim(file.path(tables, "BLA_marker_scores.tsv"), stringsAsFactors = FALSE)
symbols <- read.delim(gzfile(file.path(tables, "tx2gene.tsv.gz")), stringsAsFactors = FALSE)
symbols <- symbols[!duplicated(symbols$gene_id), ]

coldata <- sheet[match(colnames(counts), sheet$sample), ]
stopifnot(!anyNA(coldata$sample))
coldata$kept_fraction <- metrics$kept_fraction[match(coldata$run, metrics$run)]
for (term in terms[1:2]) coldata[[term]] <- markers[[term]][match(coldata$sample, markers$sample)]
stopifnot(!anyNA(coldata[, terms]))
coldata$group <- factor(coldata$group)
rownames(coldata) <- coldata$sample
counts <- round(counts); mode(counts) <- "integer"
counts <- counts[rowSums(counts >= 10) >= 7, ]
cat("genes after the count filter:", nrow(counts), "; libraries:", ncol(counts), "\n")

# 1. Eight models: the group term alone and with every subset of the three terms.
fit_one <- function(name) {
  dds <- DESeq(DESeqDataSetFromMatrix(counts, coldata, as.formula(designs[[name]])), quiet = TRUE)
  tested <- test_contrast(dds, contrast, 10, 0.75, 0.05)
  padj <- contrast_padj(tested)
  wald <- as.data.frame(tested$wald)[, c("log2FoldChange", "lfcSE", "pvalue")]
  wald$padj <- padj[rownames(wald)]
  list(name = name, tested = length(padj), hits = names(padj)[padj < 0.05], wald = wald)
}
fits <- mclapply(names(designs), fit_one, mc.cores = cores)
stopifnot(all(vapply(fits, function(f) is.list(f) && !is.null(f$wald), logical(1))))
names(fits) <- names(designs)

base <- fits$group_only$wald
base_hits <- fits$group_only$hits
cat("group-only model: genes at adjusted p < 0.05:", length(base_hits), "\n")
summary_rows <- lapply(fits, function(f) {
  w <- f$wald
  shared <- intersect(rownames(w), rownames(base))
  h <- intersect(base_hits, shared)
  data.frame(
    model = f$name, design = designs[[f$name]], genes_tested = f$tested,
    genes_padj_below_0.05 = length(f$hits),
    base_genes_still_below_0.05 = length(intersect(f$hits, base_hits)),
    base_genes_with_wald_test = length(h),
    base_genes_same_sign = sum(sign(w[h, "log2FoldChange"]) == sign(base[h, "log2FoldChange"])),
    base_genes_median_abs_log2fc = round(median(abs(w[h, "log2FoldChange"])), 3),
    base_genes_median_log2fc_ratio = round(median(w[h, "log2FoldChange"] / base[h, "log2FoldChange"]), 3),
    base_genes_median_se_ratio = round(median(w[h, "lfcSE"] / base[h, "lfcSE"]), 3),
    base_genes_p_below_0.05 = sum(w[h, "pvalue"] < 0.05, na.rm = TRUE),
    all_genes_share_p_below_0.05 = round(mean(w[shared, "pvalue"] < 0.05, na.rm = TRUE), 4))
})
summary_table <- do.call(rbind, summary_rows)
write.table(summary_table, file.path(out, "adjustment_terms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summary_table[, c("model", "genes_tested", "genes_padj_below_0.05", "base_genes_still_below_0.05",
                        "base_genes_same_sign", "base_genes_median_log2fc_ratio", "base_genes_p_below_0.05")],
      row.names = FALSE)

genes <- data.frame(gene_id = base_hits,
                    gene_symbol = symbols$gene_symbol[match(base_hits, symbols$gene_id)],
                    stringsAsFactors = FALSE)
genes$in_choroid_panel <- genes$gene_symbol %in% panel
for (name in names(fits)) {
  w <- fits[[name]]$wald
  genes[[paste0("log2fc_", name)]] <- round(w[base_hits, "log2FoldChange"], 3)
  genes[[paste0("padj_", name)]] <- signif(w[base_hits, "padj"], 3)
}
genes <- genes[order(genes$padj_group_only), ]
write.table(genes, file.path(out, "adjustment_terms_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
without_panel <- !genes$in_choroid_panel
cat("genes of the group-only model in the marker panel:", paste(sort(genes$gene_symbol[genes$in_choroid_panel]), collapse = ", "),
    "\nwithout them:", sum(without_panel), "genes; median |log2 fold change|",
    round(median(abs(genes$log2fc_group_only[without_panel])), 3), "with the group term alone and",
    round(median(abs(genes$log2fc_choroid[without_panel]), na.rm = TRUE), 3), "with the choroid plexus score added\n")
cat("still below 0.05 with the choroid plexus score alone:",
    paste(genes$gene_symbol[!is.na(genes$padj_choroid) & genes$padj_choroid < 0.05], collapse = ", "), "\n")

# 2. Difference of each term between the two groups, against every split of
# their libraries into groups of the same sizes.
pair <- coldata[coldata$group %in% contrast[2:3], ]
is_numerator <- pair$group == contrast[2]
splits <- combn(nrow(pair), sum(is_numerator))
exact <- do.call(rbind, lapply(names(terms), function(name) {
  value <- pair[[terms[[name]]]]
  observed <- mean(value[is_numerator]) - mean(value[!is_numerator])
  total <- sum(value)
  n1 <- sum(is_numerator); n2 <- sum(!is_numerator)
  sums <- colSums(matrix(value[splits], nrow = n1))
  differences <- sums / n1 - (total - sums) / n2
  tolerance <- 1e-9
  data.frame(term = terms[[name]],
             mean_numerator = round(mean(value[is_numerator]), 4),
             mean_denominator = round(mean(value[!is_numerator]), 4),
             difference = round(observed, 4), splits = ncol(splits),
             splits_at_least_as_large_same_direction = sum(sign(observed) * differences >= abs(observed) - tolerance),
             splits_at_least_as_large_either_direction = sum(abs(differences) >= abs(observed) - tolerance))
}))
exact$share_same_direction <- round(exact$splits_at_least_as_large_same_direction / exact$splits, 4)
exact$share_either_direction <- round(exact$splits_at_least_as_large_either_direction / exact$splits, 4)
write.table(exact, file.path(out, "marker_difference_exact.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(exact, row.names = FALSE)

# 3. The workflow's 100 shuffles: the difference that each shuffle puts
# between the groups, next to the number of genes that its refit reported.
difference <- function(cd, term) mean(cd[[term]][cd$group == contrast[2]]) - mean(cd[[term]][cd$group == contrast[3]])
per_shuffle <- as.data.frame(t(sapply(1:100, function(i) {
  shuffled <- shuffle_within(coldata, contrast, i)
  vapply(terms, function(term) difference(shuffled, term), numeric(1))
})))
names(per_shuffle) <- paste0("difference_", names(terms))
per_shuffle <- cbind(shuffle = 1:100, round(per_shuffle, 4))
for (analysis in c("BLA", "BLA_adjusted")) {
  refits <- read.delim(file.path(shuffle_dir, paste0("v1.1_label_shuffle_", analysis, ".tsv")))
  refits <- refits[refits$contrast == "H24_vs_S24" & refits$labels != "real", ]
  per_shuffle[[paste0("genes_", analysis)]] <- refits$hits[match(paste0("shuffle", 1:100), refits$labels)]
}
write.table(per_shuffle, file.path(out, "shuffles_and_marker_difference.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
observed <- abs(exact$difference[exact$term == "choroid_plexus"])
as_large <- abs(per_shuffle$difference_choroid) >= observed
cat("shuffles with a choroid plexus difference at least as large as the real one:", sum(as_large),
    "; genes in the group-only model:", paste(sort(per_shuffle$genes_BLA[as_large], decreasing = TRUE), collapse = ", "),
    "\nlargest gene count among the other shuffles:", max(per_shuffle$genes_BLA[!as_large]),
    "\nSpearman correlation of the gene count with the absolute difference: group-only",
    round(cor(abs(per_shuffle$difference_choroid), per_shuffle$genes_BLA, method = "spearman"), 3),
    "; adjusted", round(cor(abs(per_shuffle$difference_choroid), per_shuffle$genes_BLA_adjusted, method = "spearman"), 3), "\n")

# The shuffle numbers are those of the workflow only if this script draws the
# same shuffles. Refit the shuffle with the longest list and compare.
longest <- which.max(per_shuffle$genes_BLA)
refit <- DESeq(DESeqDataSetFromMatrix(counts, shuffle_within(coldata, contrast, longest), ~ group), quiet = TRUE)
refit_genes <- sum(contrast_padj(test_contrast(refit, contrast, 10, 0.75, 0.05)) < 0.05)
cat("refit of shuffle", longest, ":", refit_genes, "genes; the workflow's table:", per_shuffle$genes_BLA[longest], "\n")
stopifnot(refit_genes == per_shuffle$genes_BLA[longest])

suppressPackageStartupMessages(library(DESeq2))
# Two groups of 8 with no group effect. Mode "zi": 3,000 genes are switched on
# in each sample at random. Mode "nb": the same genes follow a negative
# binomial with dispersions of 1 to 10. Counts genes at padj < 0.05.
#
# Rscript zero_in_one_group_null_simulation.R <workflow/scripts/lib> <datasets> <zi|nb>
args <- commandArgs(TRUE); lib <- args[1]
source(file.path(lib, "results_table.R")); source(file.path(lib, "contrast_test.R"))
reps <- as.integer(args[2]); mode <- args[3]; n_ord <- 2000; n_spo <- 3000; m <- 16
groups <- factor(rep(c("A", "B"), each = 8)); contrast <- c("group", "B", "A")
rows <- list(); lrt_p <- list()
for (rep in seq_len(reps)) {
  set.seed(500 + rep)
  ord <- makeExampleDESeqDataSet(n = n_ord, m = m, betaSD = 0)
  if (mode == "zi") {
    mu <- runif(n_spo, 15, 80); on_p <- runif(n_spo, 0.15, 0.6); disp <- runif(n_spo, 0.1, 0.6)
  } else {
    mu <- runif(n_spo, 20, 150); on_p <- rep(1, n_spo); disp <- runif(n_spo, 1, 10)
  }
  spo <- t(vapply(seq_len(n_spo), function(i) as.integer(rbinom(m, 1, on_p[i]) * rnbinom(m, mu = mu[i], size = 1 / disp[i])), integer(m)))
  cts <- rbind(counts(ord), spo); storage.mode(cts) <- "integer"
  rownames(cts) <- c(paste0("ord", seq_len(n_ord)), paste0("spo", seq_len(n_spo))); colnames(cts) <- paste0("s", seq_len(m))
  cts <- cts[rowSums(cts >= 10) >= 7, ]
  dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cts, data.frame(group = groups, row.names = colnames(cts)), ~ group), quiet = TRUE))
  t <- test_contrast(dds, contrast, 10, 0.75, 0.05)
  padj <- contrast_padj(t); w <- as.data.frame(t$wald); hits <- names(padj)[padj < 0.05]
  nl <- if (is.null(t$lrt)) 0 else nrow(t$lrt)
  if (nl) lrt_p[[length(lrt_p) + 1]] <- data.frame(rep = rep, gene = rownames(t$lrt), lrt_p = t$lrt$pvalue,
      wald_p = as.data.frame(t$dropped)[rownames(t$lrt), "pvalue"], padj = unname(padj[rownames(t$lrt)]),
      disp = dispersions(dds)[match(rownames(t$lrt), rownames(dds))],
      n_on = rowSums(cts[rownames(t$lrt), , drop = FALSE] > 0))
  spo_w <- grepl("^spo", rownames(w)) & !is.na(w$pvalue)
  rows[[rep]] <- data.frame(rep = rep, genes = nrow(dds), wald_tested = sum(!is.na(w$padj)), n_lrt = nl, hits = length(hits),
                            hits_lrt = sum(hits %in% rownames(t$lrt)), hits_wald_only = sum(w$padj < 0.05, na.rm = TRUE),
                            spo_n = sum(spo_w), spo_05 = sum(w$pvalue[spo_w] < 0.05), spo_001 = sum(w$pvalue[spo_w] < 0.001))
}
tab <- do.call(rbind, rows); lp <- do.call(rbind, lrt_p)
cat("mode", mode, ": null two-group datasets:", nrow(tab), "\n")
cat("datasets with any hit, both tests:", sum(tab$hits > 0), "; Wald genes alone:", sum(tab$hits_wald_only > 0), "; datasets where an LRT gene is a hit:", sum(tab$hits_lrt > 0), "\n")
cat("total hits:", sum(tab$hits), " of which LRT genes:", sum(tab$hits_lrt), "\n")
cat("LRT genes per dataset: mean", mean(tab$n_lrt), " total", if (is.null(lp)) 0 else nrow(lp), "\n")
cat("sporadic/high-dispersion genes by Wald: share p<0.05", sum(tab$spo_05) / sum(tab$spo_n), " <0.001", sum(tab$spo_001) / sum(tab$spo_n), "\n")
if (!is.null(lp)) {
  n_all <- sum(tab$spo_n) + nrow(lp)
  cat("hybrid share p<0.001:", (sum(tab$spo_001) + sum(lp$lrt_p < 0.001)) / n_all, " (Wald part alone:", sum(tab$spo_001) / n_all, ")\n")
  cat("LRT p-values: <0.05:", sum(lp$lrt_p < 0.05), " <0.001:", sum(lp$lrt_p < 0.001), " <1e-5:", sum(lp$lrt_p < 1e-5), " <1e-8:", sum(lp$lrt_p < 1e-8), "\n")
  print(head(lp[order(lp$lrt_p), ], 8), row.names = FALSE)
}

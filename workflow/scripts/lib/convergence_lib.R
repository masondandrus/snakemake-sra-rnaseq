# Gene-level state on one evidence axis, and the overlap test between two axes.
#
# A gene is in one of three states on an axis:
#   positive       evaluable and named by the axis
#   negative       evaluable and not named by the axis
#   not_evaluable  the axis could not have named it (no identifier in the
#                  axis's species, or outside the axis's background)
# When the axis itself was skipped, every gene gets axis_skipped.

# bridge:     data frame gene_id, key  (key = the gene's identifier in the
#             axis's identifier space; several rows per gene when a gene has
#             several orthologs; genes without an identifier are absent)
# axis_keys:  identifiers the axis names
# background: identifiers the axis could have named, or NULL for "any"
gene_states <- function(universe_ids, bridge, axis_keys, background = NULL) {
  bridge <- bridge[!is.na(bridge$key) & bridge$key != "", , drop = FALSE]
  in_bg <- if (is.null(background)) rep(TRUE, nrow(bridge)) else bridge$key %in% background
  evaluable <- unique(bridge$gene_id[in_bg])
  positive <- unique(bridge$gene_id[in_bg & bridge$key %in% axis_keys])
  state <- ifelse(universe_ids %in% positive, "positive",
             ifelse(universe_ids %in% evaluable, "negative", "not_evaluable"))
  setNames(state, universe_ids)
}

# One-sided Fisher's exact test: are genes positive on `ref` positive on
# `axis` more often than other genes? Only genes evaluable on both count.
overlap_test <- function(ref_state, axis_state) {
  both <- ref_state %in% c("positive", "negative") & axis_state %in% c("positive", "negative")
  r <- ref_state[both] == "positive"
  a <- axis_state[both] == "positive"
  n <- sum(both)
  tab <- matrix(c(sum(r & a), sum(r & !a), sum(!r & a), sum(!r & !a)), nrow = 2)
  out <- data.frame(n_universe = n, n_reference = sum(r), n_axis = sum(a),
                    n_both = sum(r & a),
                    expected = if (n > 0) sum(r) * sum(a) / n else NA_real_,
                    odds_ratio = NA_real_, p_greater = NA_real_)
  if (n > 0 && sum(r) > 0 && sum(a) > 0 && sum(!r) > 0 && sum(!a) > 0) {
    ft <- fisher.test(tab, alternative = "greater")
    out$odds_ratio <- unname(ft$estimate)
    out$p_greater <- ft$p.value
  }
  out
}

# Rows of an axis table that reach each gene.
#
# bridge: data frame gene_id, key; several rows per gene when the gene has
#         several identifiers in the axis's species
# tab:    the axis table with its key column; one row per key is used, the
#         first in the table
# Returns one row per gene and matched identifier with the axis's columns and
# `match_rank`. Rank 1 is the gene's identifier that comes first in the axis
# table. The axis scripts sort their tables by strength, so rank 1 is the
# strongest row where the axis has a statistic, and the order of the supplied
# file otherwise.
axis_matches <- function(bridge, tab, meta_cols = character()) {
  tab <- tab[!is.na(tab$key) & tab$key != "" & !duplicated(tab$key), c("key", meta_cols), drop = FALSE]
  tab$position <- seq_len(nrow(tab))
  bridge <- unique(bridge[!is.na(bridge$key) & bridge$key != "", c("gene_id", "key"), drop = FALSE])
  rows <- merge(bridge, tab, by = "key")
  rows <- rows[order(rows$gene_id, rows$position), , drop = FALSE]
  rows$match_rank <- stats::ave(rows$position, rows$gene_id, FUN = seq_along)
  rows$position <- NULL
  rownames(rows) <- NULL
  rows[, c("gene_id", "key", "match_rank", meta_cols), drop = FALSE]
}

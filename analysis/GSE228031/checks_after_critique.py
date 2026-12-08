#!/usr/bin/env python3
"""Checks of 2026-12-08 on the exported GSE228031 tables.

1. Shrunken against unshrunken fold changes in every results table.
2. Ttr and the choroid plexus score within each group of the amygdala.

Usage: checks_after_critique.py <tables directory> <output directory>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

tables, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)

rows, hits = [], []
for path in sorted(glob.glob(os.path.join(tables, "*_vs_*.results.tsv.gz"))):
    name = os.path.basename(path).replace(".results.tsv.gz", "")
    d = pd.read_csv(path, sep="\t")
    t = d[d.padj_status.isin(["tested", "independent_filtering"])].dropna(subset=["log2FoldChange", "log2FoldChange_unshrunk"])
    top = t.reindex(t.stat.abs().sort_values(ascending=False).index).head(500)
    sig = d[d.padj < 0.05]
    ratio = sig.log2FoldChange.abs() / sig.log2FoldChange_unshrunk.abs()
    rows.append({
        "table": name, "genes": len(t),
        "spearman": round(t.log2FoldChange.corr(t.log2FoldChange_unshrunk, method="spearman"), 3),
        "same_sign_top500": round((np.sign(top.log2FoldChange) == np.sign(top.log2FoldChange_unshrunk)).mean(), 3),
        "hits": len(sig), "hits_shrunk_below_10_percent": int((ratio < 0.1).sum()),
    })
    for r, share in zip(sig.itertuples(), ratio):
        hits.append({"table": name, "gene": r.gene_symbol, "baseMean": round(r.baseMean, 1),
                     "log2FoldChange_unshrunk": round(r.log2FoldChange_unshrunk, 3),
                     "log2FoldChange": round(r.log2FoldChange, 3), "lfcSE": round(r.lfcSE, 3),
                     "stat": round(r.stat, 2), "padj": float(f"{r.padj:.3g}"), "kept_share": round(share, 3)})
pd.DataFrame(rows).to_csv(os.path.join(out, "shrinkage_by_table.tsv"), sep="\t", index=False)
pd.DataFrame(hits).to_csv(os.path.join(out, "shrinkage_of_hits.tsv"), sep="\t", index=False)

sheet = pd.read_csv(os.path.join(tables, "samples.tsv"), sep="\t").set_index("sample")
scores = pd.read_csv(os.path.join(tables, "BLA_marker_scores.tsv"), sep="\t").set_index("sample")
tpm = pd.read_csv(os.path.join(tables, "BLA_gene_tpm.tsv.gz"), sep="\t", index_col=0)
res = pd.read_csv(os.path.join(tables, "BLA_H24_vs_S24.results.tsv.gz"), sep="\t")
ttr = tpm.loc[res.loc[res.gene_symbol == "Ttr", "gene_id"].iloc[0]]
per_library = pd.DataFrame({"group": sheet.loc[tpm.columns, "group"], "Ttr_tpm": ttr.round(1),
                            "choroid_plexus_score": scores.loc[tpm.columns, "choroid_plexus"].round(3)})
per_library.sort_values(["group", "Ttr_tpm"]).to_csv(os.path.join(out, "ttr_by_library.tsv"), sep="\t", index_label="sample")
panel = ["Ttr", "Folr1", "Prlr", "Kl", "Clic6", "Kcnj13", "Enpp2", "Slc4a5", "Otx2"]
ids = res.drop_duplicates("gene_symbol").set_index("gene_symbol").gene_id.reindex(panel).dropna()
saline = per_library.index[per_library.group.isin(["S24", "SS"])]
r = np.log2(tpm.loc[ids.values, saline] + 1).T.corr().values
pairs = r[np.triu_indices(len(r), 1)]
pd.DataFrame([{"libraries": len(saline), "panel_genes": len(ids), "Ttr_min": round(ttr[saline].min(), 1),
               "Ttr_max": round(ttr[saline].max(), 1), "median_pairwise_r": round(float(np.median(pairs)), 3),
               "min_pairwise_r": round(float(pairs.min()), 3)}]).to_csv(
    os.path.join(out, "choroid_panel_in_saline_groups.tsv"), sep="\t", index=False)
summary = per_library.groupby("group").Ttr_tpm.agg(["count", "min", "median", "max", lambda v: int((v > 1000).sum())])
summary.columns = ["libraries", "min", "median", "max", "above_1000"]
summary.to_csv(os.path.join(out, "ttr_by_group.tsv"), sep="\t")
print(pd.DataFrame(rows).to_string(index=False))
print(summary.to_string())

#!/usr/bin/env python3
"""Score each sample on user-declared marker panels.

A panel is a list of gene symbols that mark a tissue or cell type, for example
choroid plexus. The score is the mean, over the panel's genes, of log2(TPM + 1)
standardized across the samples of the analysis. A design may name a panel as
a covariate, and the component screen tests every panel.
"""

import argparse
import json
import sys

import numpy as np
import pandas as pd


def score(tpm, symbols, panels, min_genes=2):
    """tpm: genes x samples; symbols: gene_id -> symbol. Returns samples x panels."""
    logged = np.log2(tpm + 1)
    out = pd.DataFrame(index=tpm.columns)
    used = {}
    for name, wanted in panels.items():
        ids = [g for g in logged.index if symbols.get(g) in set(wanted)]
        sub = logged.loc[ids]
        sub = sub[sub.std(axis=1) > 1e-9]
        found = sorted(symbols[g] for g in sub.index)
        if len(sub) < min_genes:
            raise ValueError(
                f"marker panel '{name}': {len(sub)} of its genes vary in this analysis "
                f"({found}); a panel needs at least {min_genes}"
            )
        z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1), axis=0)
        out[name] = z.mean()
        used[name] = found
    return out, used


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tpm", required=True)
    ap.add_argument("--tx2gene", required=True)
    ap.add_argument("--panels", required=True, help="JSON object: panel name -> list of gene symbols")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    tpm = pd.read_csv(args.tpm, sep="\t", index_col=0)
    t2g = pd.read_csv(args.tx2gene, sep="\t").drop_duplicates("gene_id")
    symbols = dict(zip(t2g["gene_id"], t2g["gene_symbol"]))
    scores, used = score(tpm, symbols, json.loads(args.panels))
    scores.insert(0, "sample", scores.index)
    scores.to_csv(args.out, sep="\t", index=False)
    for name, genes in used.items():
        print(f"{name}: {len(genes)} genes: {', '.join(genes)}", file=sys.stderr)


if __name__ == "__main__":
    main()

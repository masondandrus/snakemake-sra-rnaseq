"""Compare a results table with the copy under tests/golden.

A golden table says what the workflow wrote before a change. A change that is
meant to alter it rewrites it with PIPELINE_TEST_WRITE_GOLDEN=1 and says so in
its pull request. Text, identifiers, counts of samples and missing values must
be equal. Other numbers may differ by the rounding of another linear algebra
library.
"""

import gzip
import os
import pathlib

import numpy as np
import pandas as pd

GOLDEN = pathlib.Path(__file__).resolve().parents[1] / "golden"
WRITE = os.environ.get("PIPELINE_TEST_WRITE_GOLDEN") == "1"
RTOL = 1e-4
ATOL = 1e-6


def differences(new, old, rtol=RTOL, atol=ATOL):
    """One line per difference between two tables; an empty list when they agree."""
    if list(new.columns) != list(old.columns):
        return [f"columns: {list(new.columns)} where the golden table has {list(old.columns)}"]
    if list(new["gene_id"]) != list(old["gene_id"]):
        moved = set(new["gene_id"]) == set(old["gene_id"])
        if not moved:
            return [f"genes: {sorted(set(new['gene_id']) ^ set(old['gene_id']))[:10]} are in one table only"]
        # Two genes with p-values equal to the last digits may trade places.
        new = new.set_index("gene_id").loc[old["gene_id"]].reset_index()
    found = []
    for column in old.columns:
        a, b = new[column], old[column]
        if pd.api.types.is_float_dtype(a) and pd.api.types.is_float_dtype(b):
            a, b = a.to_numpy(), b.to_numpy()
            if "pvalue" in column or "padj" in column:
                a, b = (np.log10(np.maximum(v, 1e-300)) for v in (a, b))
            same = np.isclose(a, b, rtol=rtol, atol=atol, equal_nan=True)
        else:
            same = ((a == b) | (a.isna() & b.isna())).to_numpy()
        for i in np.flatnonzero(~same)[:3]:
            found.append(f"{column} of {old['gene_id'].iloc[i]}: {new[column].iloc[i]} "
                         f"where the golden table has {old[column].iloc[i]}")
        if (~same).sum() > 3:
            found.append(f"{column}: {(~same).sum()} rows differ")
    return found


def check(path, name):
    """Compare the table at `path` with tests/golden/<name>.tsv.gz, or write that file."""
    golden = GOLDEN / f"{name}.tsv.gz"
    if WRITE:
        golden.parent.mkdir(parents=True, exist_ok=True)
        with open(golden, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            handle.write(pathlib.Path(path).read_bytes())
        return
    found = differences(pd.read_csv(path, sep="\t"), pd.read_csv(golden, sep="\t"))
    assert not found, f"{path} differs from {golden.name}:\n" + "\n".join(found)

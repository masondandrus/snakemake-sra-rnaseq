#!/usr/bin/env python3
"""Look up the choroid plexus marker panel in the authors' H24 against S24
table of each of the six regions (GSE228031_DEGlists.xlsx from the GEO record).

python markers_across_regions.py --workbook GSE228031_DEGlists.xlsx --out FILE
"""
import argparse
import pathlib
import sys

import openpyxl
import pandas as pd

PANEL = ["Ttr", "Folr1", "Prlr", "Kl", "Clic6", "Kcnj13", "Enpp2", "Slc4a5", "Otx2"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workbook", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = pathlib.Path(args.out)
    if out.exists():
        sys.exit(f"refusing to overwrite {out}")
    wb = openpyxl.load_workbook(args.workbook, read_only=True)
    rows = []
    for name in wb.sheetnames:
        if not name.startswith("H24vsS24_"):
            continue
        cells = list(wb[name].iter_rows(values_only=True))
        table = pd.DataFrame(cells[1:], columns=cells[0])
        symbol = next(c for c in table.columns if str(c).lower() in ("gene", "symbol", "gene_name", "genename", "external_gene_name"))
        for column in ("log2FoldChange", "pvalue"):
            table[column] = pd.to_numeric(table[column], errors="coerce")
        found = table[table[symbol].isin(PANEL)]
        for _, row in found.iterrows():
            rows.append({"region": name.split("_", 1)[1], "gene": row[symbol],
                         "log2FoldChange": round(row["log2FoldChange"], 3), "pvalue": row["pvalue"]})
    result = pd.DataFrame(rows)
    result["up_at_p_below_0.05"] = (result["log2FoldChange"] > 0) & (result["pvalue"] < 0.05)
    result.to_csv(out, sep="\t", index=False)
    print(result.groupby("region")["up_at_p_below_0.05"].agg(["sum", "size"]))


if __name__ == "__main__":
    main()

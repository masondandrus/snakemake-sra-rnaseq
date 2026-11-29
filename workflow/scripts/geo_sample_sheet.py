#!/usr/bin/env python3
"""Build a sample sheet from a GEO series matrix and an SRA run table.

Needs no account anywhere. The two inputs are public files:

    series matrix   https://ftp.ncbi.nlm.nih.gov/geo/series/GSEnnn/GSE.../matrix/
    run table       NCBI E-utilities, efetch db=sra rettype=runinfo for the BioProject

Every "key: value" sample characteristic in the matrix becomes a column. The
script writes one row per run and never guesses a label.

    python workflow/scripts/geo_sample_sheet.py \\
        --matrix GSE228031_series_matrix.txt.gz --runinfo runinfo.csv \\
        --keep "brain region=BLA,NAc" \\
        --sample "{brain_region}_{group}_m{mouse_id}" \\
        --out config/studies/GSE228031/samples.tsv
"""

import argparse
import csv
import gzip
import pathlib
import re
import sys

import pandas as pd


def column_name(key: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", key.strip()).strip("_").lower()


def read_matrix(path: pathlib.Path) -> pd.DataFrame:
    opener = gzip.open if path.suffix == ".gz" else open
    fields: dict[str, list[list[str]]] = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_"):
                parts = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                fields.setdefault(parts[0], []).append(parts[1:])
    if "!Sample_geo_accession" not in fields:
        sys.exit(f"{path} holds no !Sample_geo_accession line; is it a series matrix?")

    table = pd.DataFrame({
        "gsm": fields["!Sample_geo_accession"][0],
        "title": fields["!Sample_title"][0],
    })
    for values in fields.get("!Sample_characteristics_ch1", []):
        keys = {v.split(":", 1)[0] for v in values if ":" in v}
        if len(keys) != 1:
            sys.exit(f"A characteristics row mixes keys {sorted(keys)}; cannot make one column.")
        name = column_name(keys.pop())
        if name in table:
            sys.exit(f"Two characteristics rows map to the column '{name}'.")
        table[name] = [v.split(":", 1)[1].strip() if ":" in v else "" for v in values]
    for values in fields.get("!Sample_relation", []):
        if all("sra?term=" in v for v in values):
            table["srx"] = [v.rsplit("=", 1)[1] for v in values]
        elif all("/biosample/" in v for v in values):
            table["biosample"] = [v.rsplit("/", 1)[1] for v in values]
    return table


def build(matrix: pd.DataFrame, runinfo: pd.DataFrame, keep: list[str], template: str) -> pd.DataFrame:
    for rule in keep:
        key, _, wanted = rule.partition("=")
        col = column_name(key)
        if col not in matrix:
            sys.exit(f"--keep names '{key}', but the matrix has columns {list(matrix.columns)}")
        matrix = matrix[matrix[col].isin([w.strip() for w in wanted.split(",")])]
    if matrix.empty:
        sys.exit("No sample is left after --keep.")

    runs = runinfo.rename(columns={
        "Run": "run", "SampleName": "gsm", "LibraryLayout": "library_layout",
        "Experiment": "run_srx", "spots": "spots",
    })[["run", "gsm", "library_layout", "run_srx", "spots"]]
    sheet = matrix.merge(runs, on="gsm", how="left")

    missing = sheet[sheet["run"].isna()]["gsm"].tolist()
    if missing:
        sys.exit(f"{len(missing)} sample(s) have no run in the run table, e.g. {missing[:5]}")
    if "srx" in sheet and not (sheet["srx"] == sheet["run_srx"]).all():
        sys.exit("The experiment accessions in the matrix and the run table disagree.")

    try:
        sheet["sample"] = [template.format(**row) for row in sheet.to_dict("records")]
    except KeyError as err:
        sys.exit(f"--sample names the column {err}, but the columns are {list(sheet.columns)}")
    sheet["sample"] = sheet["sample"].str.replace(r"[^A-Za-z0-9_.-]", "_", regex=True)

    lead = ["run", "sample", "library_layout"]
    rest = [c for c in sheet.columns if c not in lead + ["run_srx", "title"]]
    return sheet[lead + rest + ["title"]].sort_values(["sample", "run"]).reset_index(drop=True)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matrix", required=True, help="GEO series matrix, .txt or .txt.gz")
    ap.add_argument("--runinfo", required=True, help="SRA run table, CSV in runinfo format")
    ap.add_argument("--keep", action="append", default=[],
                    help='keep samples by characteristic, e.g. "brain region=BLA,NAc"; repeatable')
    ap.add_argument("--sample", default="{gsm}",
                    help="template for the sample name, built from column names")
    ap.add_argument("--out", required=True, help="path of the sample sheet to write")
    ap.add_argument("--force", action="store_true", help="overwrite --out if it exists")
    args = ap.parse_args(argv)

    out = pathlib.Path(args.out)
    if out.exists() and not args.force:
        sys.exit(f"{out} exists. Choose another --out or pass --force.")

    sheet = build(read_matrix(pathlib.Path(args.matrix)), pd.read_csv(args.runinfo),
                  args.keep, args.sample)
    out.parent.mkdir(parents=True, exist_ok=True)
    sheet.to_csv(out, sep="\t", index=False)

    per_sample = sheet.groupby("sample")["run"].nunique()
    print(f"wrote {out}: {len(sheet)} runs, {per_sample.size} samples")
    if (per_sample > 1).any():
        print(f"{int((per_sample > 1).sum())} sample(s) have more than one run")
    print(f"layouts: {sheet['library_layout'].value_counts().to_dict()}")


if __name__ == "__main__":
    main()

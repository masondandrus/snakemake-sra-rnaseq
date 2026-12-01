#!/usr/bin/env python3
"""One row of technical metrics per library, from the fastp and salmon outputs.

The table feeds the screen for technical structure in each analysis, and a
design may name any of its numeric columns as a covariate.
"""

import argparse
import gzip
import json
import pathlib
import sys

import pandas as pd

RRNA_BIOTYPES = {"rRNA", "Mt_rRNA", "rRNA_pseudogene"}


def read_biotypes(fasta):
    """Transcript id (no version) -> (gene symbol, biotype) from GENCODE headers."""
    opener = gzip.open if str(fasta).endswith(".gz") else open
    table = {}
    with opener(fasta, "rt") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            fields = line[1:].strip().split("|")
            if len(fields) >= 8:
                table[fields[0].split(".")[0]] = (fields[5], fields[7])
    return table


def fastp_metrics(report):
    before = report["summary"]["before_filtering"]
    after = report["summary"]["after_filtering"]
    paired = "read2_before_filtering" in report
    total = before["total_reads"]
    trimmed = report.get("adapter_cutting", {}).get("adapter_trimmed_reads")
    return {
        "read_pairs": total // 2 if paired else total,
        "kept_fraction": after["total_reads"] / total if total else None,
        "q30_rate": before.get("q30_rate"),
        "duplication_rate": report.get("duplication", {}).get("rate"),
        "insert_size_peak": report.get("insert_size", {}).get("peak") if paired else None,
        "adapter_trimmed_fraction": trimmed / total if trimmed is not None and total else None,
    }


def salmon_metrics(meta, lib):
    processed = meta["num_processed"]

    def share(key):
        return meta[key] / processed if key in meta and processed else None

    return {
        "mapping_rate": meta["num_mapped"] / processed if processed else None,
        "decoy_fraction": share("num_decoy_fragments"),
        "filtered_fraction": share("num_fragments_filtered_vm"),
        "mapped_fragments": meta["num_mapped"],
        "library_type": lib.get("expected_format"),
    }


def composition(quant, biotypes):
    """Shares of assigned reads in ribosomal RNA, mitochondrial genes and the top gene."""
    total = quant["NumReads"].sum()
    if not biotypes or total <= 0:
        return {}
    tx = quant["Name"].str.split(".").str[0]
    symbol = tx.map(lambda t: biotypes.get(t, ("", ""))[0])
    biotype = tx.map(lambda t: biotypes.get(t, ("", ""))[1])
    by_gene = quant["NumReads"].groupby(symbol).sum()
    by_gene = by_gene[by_gene.index != ""]
    out = {
        "rrna_fraction": quant.loc[biotype.isin(RRNA_BIOTYPES), "NumReads"].sum() / total,
        "mito_fraction": quant.loc[symbol.str.lower().str.startswith("mt-"), "NumReads"].sum() / total,
    }
    if len(by_gene):
        out["top_gene"] = by_gene.idxmax()
        out["top_gene_fraction"] = by_gene.max() / total
    return out


def build(samples, fastp_dir, salmon_dir, biotypes):
    rows = []
    for record in samples.itertuples():
        run = record.run
        row = {"run": run, "sample": record.sample}
        fastp = pathlib.Path(fastp_dir) / f"{run}.fastp.json"
        if fastp.exists():
            row.update(fastp_metrics(json.loads(fastp.read_text())))
        folder = pathlib.Path(salmon_dir) / run
        meta, lib = folder / "aux_info" / "meta_info.json", folder / "lib_format_counts.json"
        if meta.exists():
            row.update(salmon_metrics(json.loads(meta.read_text()),
                                      json.loads(lib.read_text()) if lib.exists() else {}))
        if (folder / "quant.sf").exists():
            row.update(composition(pd.read_csv(folder / "quant.sf", sep="\t"), biotypes))
        rows.append(row)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--fastp-dir", required=True)
    ap.add_argument("--salmon-dir", required=True)
    ap.add_argument("--transcriptome", help="GENCODE transcript FASTA; enables the composition columns")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    samples = pd.read_csv(args.samples, sep="\t", dtype=str)
    biotypes = {}
    if args.transcriptome and pathlib.Path(args.transcriptome).exists():
        biotypes = read_biotypes(args.transcriptome)
    table = build(samples, args.fastp_dir, args.salmon_dir, biotypes)
    table.to_csv(args.out, sep="\t", index=False)
    print(f"{len(table)} libraries, {table.shape[1] - 2} metric columns, "
          f"composition {'on' if biotypes else 'off'}", file=sys.stderr)


if __name__ == "__main__":
    main()

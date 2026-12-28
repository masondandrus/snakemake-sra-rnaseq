#!/usr/bin/env python3
"""Compare this workflow's results for GSE228031 with the tables the authors deposited.

Inputs, all in one folder (--tables):
  <region>_<contrast>.results.tsv.gz and <region>_adjusted_<contrast>.results.tsv.gz
  <region>_marker_scores.tsv, samples.tsv, tx2gene.tsv.gz
  geo_suppl/GSE228031_DEGlists.xlsx, GSE228031_AnnotationFile.csv.gz,
  geo_suppl/GSE228031_deseq2_<region>_cpm.csv.gz

The authors called a gene differentially expressed at nominal p < 0.05 and a
fold change beyond 30% (Browne et al. 2023, https://doi.org/10.1126/sciadv.adg8558).
The comparison reads that rule as |log2 fold change| > log2(1.3). The table
fold_rule_two_readings.tsv counts every deposited sheet under that reading and
under the other one, a fold change above 1.3 or below 0.7.
"""

import argparse
import math
import pathlib

import numpy as np
import openpyxl
import pandas as pd

CONTRASTS = {"H24_vs_S24": "H24vsS24", "SH_vs_SS": "SHvsSS", "HS_vs_SS": "HSvsSS", "HH_vs_SS": "HHvsSS"}
ALL_REGIONS = ["BLA", "dStri", "NAc", "mPFC", "vHPC", "VTA"]
FOLD = math.log2(1.3)
FOLD_DOWN_LINEAR = math.log2(0.7)
NUMERIC = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]


def read_authors(workbook, regions):
    wb = openpyxl.load_workbook(workbook, read_only=True)
    tables = {}
    for region in regions:
        for contrast, label in CONTRASTS.items():
            rows = list(wb[f"{label}_{region}"].iter_rows(values_only=True))
            df = pd.DataFrame(rows[1:], columns=rows[0]).iloc[:, :9]
            df[NUMERIC] = df[NUMERIC].apply(pd.to_numeric, errors="coerce")
            tables[(region, contrast)] = df.set_index("ensembl_gene_id")
    return tables


def authors_deg(table):
    return table[(table["pvalue"] < 0.05) & (table["log2FoldChange"].abs() > FOLD)]


def fold_rule_readings(tables):
    """Genes that the authors' rule calls in every sheet, under two readings of
    "FC +/- 30%". The readings agree on genes that go up and differ on genes
    that go down."""
    rows = []
    for (region, contrast), table in tables.items():
        nominal = table["pvalue"] < 0.05
        change = table["log2FoldChange"]
        symmetric = nominal & (change.abs() > FOLD)
        linear = nominal & ((change > FOLD) | (change < FOLD_DOWN_LINEAR))
        rows.append({
            "region": region, "contrast": contrast, "genes": len(table),
            "p_below_0.05": int(nominal.sum()),
            "symmetric_log": int(symmetric.sum()),
            "symmetric_log_up": int((symmetric & (change > 0)).sum()),
            "symmetric_log_down": int((symmetric & (change < 0)).sum()),
            "plus_minus_30_percent": int(linear.sum()),
            "plus_minus_30_percent_down": int((linear & (change < 0)).sum()),
            "padj_below_0.05": int((table["padj"] < 0.05).sum()),
        })
    return pd.DataFrame(rows)


def stated_overlaps(tables):
    """Two overlaps that the paper states for H24 against S24, recounted from
    the sheets: genes up in both the amygdala and the ventral hippocampus, and
    genes up in at least five of the six regions."""
    up = {region: set(authors_deg(tables[(region, "H24_vs_S24")]).query("log2FoldChange > 0").index)
          for region in ALL_REGIONS}
    regions_per_gene = pd.Series([g for genes in up.values() for g in genes]).value_counts()
    names = tables[("BLA", "H24_vs_S24")]["external_gene_name"]
    five = sorted(names.get(g, g) for g in regions_per_gene.index[regions_per_gene >= 5])
    return len(up["BLA"] & up["vHPC"]), five


def compare(authors, mine, adjusted):
    deg = authors_deg(authors)
    both = authors.join(mine, lsuffix="_authors", how="inner")
    both = both[both["stat_authors"].notna() & both["stat"].notna()]
    d = both[both.index.isin(deg.index)]
    same = np.sign(d["log2FoldChange_authors"]) == np.sign(d["log2FoldChange_unshrunk"])
    a = authors.join(adjusted, lsuffix="_authors", how="inner")
    a = a[a.index.isin(deg.index) & a["stat"].notna()]
    same_adjusted = np.sign(a["log2FoldChange_authors"]) == np.sign(a["log2FoldChange_unshrunk"])
    return {
        "authors_genes": len(authors),
        "authors_p_below_0.05": int((authors["pvalue"] < 0.05).sum()),
        "expected_by_chance": round(0.05 * len(authors)),
        "authors_deg": len(deg),
        "authors_padj_below_0.05": int((authors["padj"] < 0.05).sum()),
        "plain_padj_below_0.05": int((mine["padj"] < 0.05).sum()),
        "adjusted_padj_below_0.05": int((adjusted["padj"] < 0.05).sum()),
        "shared_genes": len(both),
        "r_wald_statistic": round(both["stat_authors"].corr(both["stat"]), 3),
        "r_log2_fold_change": round(both["log2FoldChange_authors"].corr(both["log2FoldChange_unshrunk"]), 3),
        "authors_deg_in_plain_model": len(d),
        "same_direction": round(float(same.mean()), 3) if len(d) else np.nan,
        "same_direction_and_p_below_0.05_plain": round(float((same & (d["pvalue"] < 0.05)).mean()), 3) if len(d) else np.nan,
        "same_direction_and_p_below_0.05_adjusted": round(float((same_adjusted & (a["pvalue"] < 0.05)).mean()), 3) if len(a) else np.nan,
        "authors_deg_at_plain_padj_0.05": int((d["padj"] < 0.05).sum()),
        "authors_deg_at_adjusted_padj_0.05": int((a["padj"] < 0.05).sum()),
    }


def panel_score(log_expression, gene_ids):
    sub = log_expression.loc[[g for g in gene_ids if g in log_expression.index]]
    sub = sub[sub.std(axis=1) > 1e-9]
    return sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1), axis=0).mean()


def marker_check(tables, region, authors, panel_ids, own_scores, sample_mouse, panel="choroid_plexus"):
    """Score the panel in the authors' own expression table and test their gene list against it."""
    ann = pd.read_csv(tables / "geo_suppl/GSE228031_AnnotationFile.csv.gz", index_col=0)
    cpm = pd.read_csv(tables / f"geo_suppl/GSE228031_deseq2_{region}_cpm.csv.gz", index_col=0)
    ann = ann[ann["Region"] == region].copy()
    dotted = ann["Sample_ID"].astype(str).str.replace("-", ".", regex=False)
    ann["column"] = np.where(("X" + dotted).isin(cpm.columns), "X" + dotted, dotted)
    ann = ann[ann["column"].isin(cpm.columns)].set_index("column")
    logged = np.log2(cpm[ann.index] + 1)
    score = panel_score(logged, panel_ids)
    mine = own_scores[[panel]].join(sample_mouse).astype({"mouse_id": int})
    paired = pd.DataFrame({"authors": score.to_numpy(), "mouse_id": ann["Mouse_ID"].to_numpy()}).merge(mine, on="mouse_id")
    expressed = logged[cpm[ann.index].mean(axis=1) >= 1]
    r = expressed.T.corrwith(score)
    deg = authors_deg(authors)
    significant = authors[authors["padj"] < 0.05]
    share = lambda ids: round(float((r.reindex(ids).dropna().abs() > 0.5).mean()), 3)
    return {
        "region": region, "panel": panel, "samples": len(ann),
        "mean_score_by_group": score.groupby(ann["Group"]).mean().round(2).to_dict(),
        "r_authors_score_with_this_workflow_by_mouse": round(paired["authors"].corr(paired[panel]), 3),
        "authors_deg": len(deg), "authors_deg_up": int((deg["log2FoldChange"] > 0).sum()),
        "share_of_authors_deg_tracking_score": share(deg.index),
        "authors_padj_below_0.05": len(significant),
        "share_of_authors_padj_genes_tracking_score": share(significant.index),
        "share_of_all_expressed_genes_tracking_score": round(float((r.abs() > 0.5).mean()), 3),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path, help="folder for the two output tables")
    ap.add_argument("--regions", nargs="+", default=["BLA", "NAc"])
    args = ap.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    summary_path = args.out / "comparison_with_authors.tsv"
    marker_path = args.out / "choroid_plexus_in_authors_data.tsv"
    readings_path = args.out / "fold_rule_two_readings.tsv"
    for path in (summary_path, marker_path, readings_path):
        if path.exists():
            raise SystemExit(f"{path} exists; choose another --out folder")

    every_sheet = read_authors(args.tables / "geo_suppl/GSE228031_DEGlists.xlsx", ALL_REGIONS)
    readings = fold_rule_readings(every_sheet)
    readings.to_csv(readings_path, sep="\t", index=False)
    shared_up, up_in_five = stated_overlaps(every_sheet)
    authors = {key: table for key, table in every_sheet.items() if key[0] in args.regions}
    rows = []
    for (region, contrast), table in authors.items():
        mine = pd.read_csv(args.tables / f"{region}_{contrast}.results.tsv.gz", sep="\t").set_index("gene_id")
        adjusted = pd.read_csv(args.tables / f"{region}_adjusted_{contrast}.results.tsv.gz", sep="\t").set_index("gene_id")
        rows.append({"region": region, "contrast": contrast, **compare(table, mine, adjusted)})
    summary = pd.DataFrame(rows)
    summary.to_csv(summary_path, sep="\t", index=False)

    t2g = pd.read_csv(args.tables / "tx2gene.tsv.gz", sep="\t").drop_duplicates("gene_id")
    symbol_to_id = dict(zip(t2g["gene_symbol"], t2g["gene_id"]))
    panel = ["Ttr", "Folr1", "Prlr", "Kl", "Clic6", "Kcnj13", "Enpp2", "Slc4a5", "Otx2"]
    sheet = pd.read_csv(args.tables / "samples.tsv", sep="\t", dtype=str).set_index("sample")
    checks = []
    for region in args.regions:
        own = pd.read_csv(args.tables / f"{region}_marker_scores.tsv", sep="\t", index_col=0)
        checks.append(marker_check(args.tables, region, authors[(region, "H24_vs_S24")],
                                   [symbol_to_id[s] for s in panel if s in symbol_to_id], own, sheet[["mouse_id"]]))
    pd.DataFrame(checks).to_csv(marker_path, sep="\t", index=False)
    print(summary.to_string(index=False))
    print(pd.DataFrame(checks).T.to_string())
    print(readings.to_string(index=False))
    print(f"up in both the amygdala and the ventral hippocampus at 24 hours: {shared_up} (the paper states 72)")
    print(f"up in at least five of six regions at 24 hours: {', '.join(up_in_five)} "
          "(the paper states Hbb-bt, Hba-a1, Depp1 and Alas2)")


if __name__ == "__main__":
    main()

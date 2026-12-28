"""The read-level fixture keeps its results table from salmon output onward.

salmon gives slightly different counts in every run, also with one thread, so
no table that starts at the reads can be compared with a stored one. The
folder tests/golden/reads_fixture/input holds one salmon run (salmon 1.10.2,
fastp 0.23.4) of the seven libraries with its library metrics, and this test
runs the workflow from there. Shrinkage is off, so the test needs no apeglm;
test_reads.py covers the shrunken fold changes.
"""

import gzip
import pathlib
import subprocess
import sys

import golden_tables
import pandas as pd
import pytest
import yaml
from test_workflow import CONDA_ARGS, REPO, USE_CONDA, failed_logs, r_ready

FIXTURE = REPO / "tests/reads"
INPUT = golden_tables.GOLDEN / "reads_fixture/input"
RULES = ["tx2gene", "tximport", "marker_scores", "deseq2_init", "deseq2_results"]


@pytest.mark.skipif(not USE_CONDA and not r_ready(), reason="R with DESeq2, tximport and WGCNA not found")
def test_the_read_level_fixture_keeps_its_results_table(tmp_path):
    config = yaml.safe_load((FIXTURE / "config.yaml").read_text())
    config["deseq2"]["lfc_shrink"] = "none"
    for folder in ("config", "resources/reference", "results/qc"):
        (tmp_path / folder).mkdir(parents=True)
    (tmp_path / "config/config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    for source, target in [(FIXTURE / "data/samples.tsv", "config/samples.tsv"),
                           (FIXTURE / "data/gene_sets.tsv", "config/gene_sets.tsv"),
                           (FIXTURE / "data/reference/transcriptome.fa.gz", "resources/reference/transcriptome.fa.gz"),
                           (INPUT / "library_metrics.tsv", "results/qc/library_metrics.tsv")]:
        (tmp_path / target).write_bytes(pathlib.Path(source).read_bytes())
    for run in pd.read_csv(FIXTURE / "data/samples.tsv", sep="\t")["run"]:
        out = tmp_path / "results/salmon" / run
        out.mkdir(parents=True)
        (out / "quant.sf").write_bytes(gzip.decompress((INPUT / f"{run}.quant.sf.gz").read_bytes()))
    table = "results/main/deseq2/treated_vs_control.results.tsv"
    done = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(REPO / "workflow/Snakefile"), "--directory", str(tmp_path),
         "--cores", "1", *CONDA_ARGS, "--allowed-rules", *RULES, "--", table],
        capture_output=True, text=True)
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-6000:] + failed_logs(tmp_path)
    golden_tables.check(tmp_path / table, "reads_fixture/main.treated_vs_control")


def example():
    return pd.DataFrame({"gene_id": ["a", "b", "c"], "log2FoldChange": [1.0, -2.0, None],
                         "pvalue": [1e-8, 0.2, None], "padj_status": ["tested", "tested", "low_detection"]})


def test_the_comparison_accepts_rounding_and_a_swap_of_rows():
    old, new = example(), example()
    new.loc[0, "log2FoldChange"] += 1e-9
    new.loc[0, "pvalue"] *= 1 + 1e-7
    assert golden_tables.differences(new, old) == []
    assert golden_tables.differences(new.iloc[[1, 0, 2]].reset_index(drop=True), old) == []


@pytest.mark.parametrize("change", [
    lambda t: t.assign(extra=1),
    lambda t: t.iloc[:2],
    lambda t: t.assign(log2FoldChange=t["log2FoldChange"] * 1.001),
    lambda t: t.assign(pvalue=t["pvalue"] * 1.01),
    lambda t: t.assign(pvalue=t["pvalue"].fillna(1.0)),
    lambda t: t.assign(padj_status="tested"),
])
def test_the_comparison_reports_a_real_change(change):
    assert golden_tables.differences(change(example()), example())

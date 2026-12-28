"""Run the workflow from reads to the report on the committed read-level fixture.

tests/reads/data holds a mini transcriptome, a mini genome, reads for seven
libraries and the planted truth; tests/fixtures/make_reads_fixture.py writes
it. The test copies the reads to the paths that the download rules would have
written, so prefetch and fasterq-dump do not run and no rule reaches the
network.

The plan test needs Snakemake only. The run needs fastp, FastQC, MultiQC,
salmon, curl, pandoc and R with DESeq2, tximport, apeglm, fgsea and rmarkdown.
With PIPELINE_TEST_USE_CONDA=1 every rule runs in the conda environment that
the workflow declares, and nothing is skipped. Without it the run uses the
tools on the path and skips when one is absent. PIPELINE_TEST_CONDA_PREFIX
names the folder that holds the environments. PIPELINE_TEST_READS_DIR names a
working directory that stays after the test.
"""

import gzip
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys

import pandas as pd
import pytest

REPO = pathlib.Path(__file__).resolve().parents[2]
FIXTURE = REPO / "tests/reads"
DATA = FIXTURE / "data"
CONTRAST = "treated_vs_control"
TARGETS = [f"results/main/report/{CONTRAST}.report.html",
           "results/qc/multiqc_report.html", "results/qc/library_metrics.tsv"]
JOBS = {
    "get_transcriptome": 1, "get_genome": 1, "salmon_decoys": 1, "salmon_index": 1,
    "fastp_pe": 6, "fastp_se": 1, "fastqc_pe": 12, "fastqc_se": 1, "multiqc": 1,
    "salmon_quant_pe": 6, "salmon_quant_se": 1, "tx2gene": 1, "tximport": 1,
    "library_metrics": 1, "marker_scores": 1, "deseq2_init": 1, "deseq2_results": 1,
    "fgsea": 1, "report_html": 1,
}
TOOLS = ["fastp", "fastqc", "multiqc", "salmon", "curl", "pandoc", "Rscript"]
R_PACKAGES = ["DESeq2", "tximport", "apeglm", "fgsea", "rmarkdown", "DT", "pheatmap", "ggrepel"]

USE_CONDA = os.environ.get("PIPELINE_TEST_USE_CONDA") == "1"
CONDA_ARGS = []
if USE_CONDA:
    CONDA_ARGS = ["--use-conda", "--conda-prefix",
                  os.environ.get("PIPELINE_TEST_CONDA_PREFIX", str(REPO / ".snakemake/conda"))]


def missing_tools():
    missing = [tool for tool in TOOLS if shutil.which(tool) is None]
    if "Rscript" not in missing:
        wanted = ", ".join(f'"{p}"' for p in R_PACKAGES)
        done = subprocess.run(
            ["Rscript", "-e", f"cat(setdiff(c({wanted}), rownames(installed.packages())))"],
            capture_output=True, text=True)
        missing += [f"R package {p}" for p in done.stdout.split()] if done.returncode == 0 else ["a working Rscript"]
    return missing


def prepare(workdir):
    """A working directory with the configuration, the sample sheet, the gene sets and the reads."""
    (workdir / "config").mkdir(parents=True, exist_ok=True)
    config = (FIXTURE / "config.yaml").read_text().replace("file://FIXTURE_DIR", DATA.as_uri())
    (workdir / "config/config.yaml").write_text(config)
    for name in ("samples.tsv", "gene_sets.tsv"):
        shutil.copy(DATA / name, workdir / "config" / name)
    (workdir / "results/fastq").mkdir(parents=True, exist_ok=True)
    for reads in sorted((DATA / "fastq").glob("*.fastq.gz")):
        shutil.copy(reads, workdir / "results/fastq" / reads.name)


def snakemake(workdir, *args):
    return subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(REPO / "workflow/Snakefile"),
         "--directory", str(workdir), "--cores", str(min(4, os.cpu_count() or 1)),
         "--allowed-rules", *JOBS, *args, "--", *TARGETS],
        capture_output=True, text=True)


def planned_jobs(output):
    """Rule name -> number of jobs, from the job table that Snakemake prints."""
    jobs = {}
    for line in output.partition("Job stats:")[2].splitlines()[3:]:
        row = re.fullmatch(r"(\w+)\s+(\d+)", line.strip())
        if not row:
            break
        jobs[row.group(1)] = int(row.group(2))
    jobs.pop("total", None)
    return jobs


def test_the_plan_starts_at_the_reads_and_ends_at_the_report(tmp_path):
    prepare(tmp_path)
    done = snakemake(tmp_path, "-n")
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    assert planned_jobs(done.stdout + done.stderr) == JOBS


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    if not USE_CONDA:
        missing = missing_tools()
        if missing:
            pytest.skip("PIPELINE_TEST_USE_CONDA is not 1 and the path lacks: " + ", ".join(missing))
    kept = os.environ.get("PIPELINE_TEST_READS_DIR")
    workdir = pathlib.Path(kept) if kept else tmp_path_factory.mktemp("reads")
    prepare(workdir)
    done = snakemake(workdir, "--show-failed-logs", *CONDA_ARGS)
    assert done.returncode == 0, done.stdout[-4000:] + done.stderr[-12000:]
    return workdir, planned_jobs(done.stdout + done.stderr)


def table(workdir, path):
    return pd.read_csv(workdir / path, sep="\t")


@pytest.fixture(scope="module")
def truth():
    return pd.read_csv(DATA / "truth.tsv", sep="\t")


def records(path):
    with gzip.open(path, "rb") as handle:
        return sum(1 for _ in handle) // 4


def test_every_rule_from_trimming_to_the_report_ran(run):
    workdir, jobs = run
    assert jobs == JOBS
    sheet = table(workdir, "config/samples.tsv")
    for row in sheet.itertuples():
        assert (workdir / f"results/qc/fastp/{row.run}.fastp.json").stat().st_size > 0
        assert (workdir / f"results/salmon/{row.run}/quant.sf").stat().st_size > 0
        mates = ["_1", "_2"] if row.library_layout == "PAIRED" else [""]
        for mate in mates:
            assert (workdir / f"results/qc/fastqc/{row.run}{mate}_fastqc.zip").stat().st_size > 0
    assert (workdir / "resources/reference/salmon_index").is_dir()
    multiqc = (workdir / "results/qc/multiqc_report.html").read_text(errors="replace")
    assert all(run_id in multiqc for run_id in sheet["run"])


def test_the_transcript_to_gene_map_covers_the_transcriptome(run, truth):
    workdir, _jobs = run
    t2g = table(workdir, "resources/reference/tx2gene.tsv")
    assert len(t2g) == truth["n_transcripts"].sum() and t2g["tx_id"].is_unique
    assert set(zip(t2g["gene_id"], t2g["gene_symbol"])) == set(zip(truth["gene_id"], truth["gene_symbol"]))


def test_trimming_keeps_the_reads_and_salmon_maps_them(run):
    """Four percent of the fragments come from spacer that only the genome holds.
    salmon leaves them unmapped. It counts a decoy fragment only when the fragment
    also shares a k-mer with a transcript, and the spacer shares none."""
    workdir, _jobs = run
    sheet = table(workdir, "config/samples.tsv").set_index("run")
    metrics = table(workdir, "results/qc/library_metrics.tsv").set_index("run")
    assert list(metrics.index) == list(sheet.index)
    for run_id, layout in sheet["library_layout"].items():
        name = f"{run_id}_1.fastq.gz" if layout == "PAIRED" else f"{run_id}.fastq.gz"
        assert metrics.loc[run_id, "read_pairs"] == records(DATA / "fastq" / name)
    assert (metrics["kept_fraction"] > 0.95).all()
    assert (1 - metrics["mapping_rate"]).between(0.01, 0.08).all()
    assert metrics["decoy_fraction"].between(0, 0.01).all()
    assert (metrics["rrna_fraction"] > 0).all() and (metrics["mito_fraction"] > 0).all()


def test_salmon_sees_inward_mates_from_both_strands(run):
    """salmon settles a library type after 50,000 mappings, which these libraries
    do not reach, so it reports its default types. The counts of the observed
    orientations show what the reads are."""
    workdir, _jobs = run
    sheet = table(workdir, "config/samples.tsv")
    for row in sheet.itertuples():
        formats = json.loads((workdir / f"results/salmon/{row.run}/lib_format_counts.json").read_text())
        assert formats["expected_format"] == ("IU" if row.library_layout == "PAIRED" else "U")
        concordant = formats["num_frags_with_concordant_consistent_mappings"]
        other = formats["num_frags_with_inconsistent_or_orphan_mappings"]
        assert concordant / (concordant + other) > 0.95, row.run
        assert 0.4 < formats["strand_mapping_bias"] < 0.6, row.run


def test_gene_counts_follow_the_simulated_fragment_counts(run, truth):
    workdir, _jobs = run
    counts = table(workdir, "results/main/counts/gene_counts.tsv").set_index("gene_id")
    truth = truth.set_index("gene_id")
    assert set(counts.index) == set(truth.index)
    for sample in counts.columns:
        observed = counts[sample].map(lambda v: math.log2(v + 1))
        expected = truth.loc[counts.index, sample].map(lambda v: math.log2(v + 1))
        assert observed.corr(expected) > 0.95, sample
        assert 0.9 < counts[sample].sum() / truth[sample].sum() < 1.02, sample


def test_the_planted_genes_have_the_smallest_p_values(run, truth):
    workdir, _jobs = run
    results = table(workdir, f"results/main/deseq2/{CONTRAST}.results.tsv")
    log = (workdir / "logs/main/deseq2/init.log").read_text()
    assert len(results) == int(re.search(r"genes after filtering: (\d+)", log).group(1))
    assert 85 <= len(results) <= 96
    planted = truth[truth["planted_log2fc"] != 0].set_index("gene_id")["planted_log2fc"]
    assert set(planted.index) <= set(results["gene_id"])
    top = results.sort_values("pvalue").head(25)
    assert top["gene_id"].isin(planted.index).sum() >= 18
    rows = results.set_index("gene_id").loc[planted.index]
    assert (rows["padj"] < 0.05).sum() >= 18
    assert ((rows["log2FoldChange_unshrunk"] > 0) == (planted > 0)).all()
    assert (results["padj"] < 0.05).sum() <= 30


def test_apeglm_gives_finite_shrunken_fold_changes(run, truth):
    workdir, _jobs = run
    log = (workdir / f"logs/main/deseq2/{CONTRAST}.log").read_text()
    assert re.search(r"^shrinkage: apeglm\s*$", log, flags=re.MULTILINE)
    results = table(workdir, f"results/main/deseq2/{CONTRAST}.results.tsv")
    tested = results[(results["padj_status"] == "tested") & (results["test"] == "wald")]
    assert len(tested) >= 80
    assert tested["log2FoldChange"].map(math.isfinite).all() and tested["lfcSE"].map(math.isfinite).all()
    planted = truth[truth["planted_log2fc"] != 0].set_index("gene_id")["planted_log2fc"]
    rows = tested.set_index("gene_id")
    rows = rows.loc[rows.index.intersection(planted.index)]
    assert len(rows) >= 18
    assert ((rows["log2FoldChange"] > 0) == (planted.loc[rows.index] > 0)).all()
    assert (rows["log2FoldChange"].abs() > 1).all()
    background = tested[~tested["gene_id"].isin(planted.index)]
    assert background["log2FoldChange"].abs().median() < 0.5


def test_enrichment_reads_the_gene_sets_file_and_finds_the_planted_sets(run):
    workdir, _jobs = run
    log = (workdir / f"logs/main/fgsea/{CONTRAST}.log").read_text()
    assert "gene sets: file config/gene_sets.tsv" in log and "msigdbr" not in log
    gsea = table(workdir, f"results/main/enrichment/{CONTRAST}.gsea.tsv").set_index("pathway")
    assert set(gsea["collection"]) == {"planted", "background"}
    assert set(gsea.index) == {"PLANTED_UP", "PLANTED_DOWN", "BACKGROUND_A", "BACKGROUND_B", "BACKGROUND_C"}
    assert gsea.loc["PLANTED_UP", "NES"] > 0 and gsea.loc["PLANTED_DOWN", "NES"] < 0
    assert gsea.loc[["PLANTED_UP", "PLANTED_DOWN"], "padj"].max() < 0.05
    ranks = table(workdir, f"results/main/enrichment/{CONTRAST}.ranks.tsv")
    assert len(ranks) >= 80
    assert (workdir / f"results/main/enrichment/{CONTRAST}.gsea.png").stat().st_size > 0


def test_the_report_holds_its_sections(run):
    workdir, _jobs = run
    report = workdir / f"results/main/report/{CONTRAST}.report.html"
    assert report.stat().st_size > 200_000
    text = report.read_text(errors="replace")
    for title in ("Summary", "Sample-level diagnostics", "Differential expression",
                  "Gene set enrichment", "Provenance"):
        assert title in text, title
    assert "PLANTED_UP" in text

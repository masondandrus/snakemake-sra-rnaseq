"""Run the workflow from salmon output to the convergence table on synthetic data.

Needs R with DESeq2, tximport and WGCNA on the path, and skips when they are
absent. With PIPELINE_TEST_USE_CONDA=1 the rules run in the workflow's own
conda environments instead, and nothing is skipped. PIPELINE_TEST_CONDA_PREFIX
names the folder that holds those environments, so every test shares them.
"""

import json
import os
import pathlib
import re
import subprocess
import sys

import golden_tables
import pandas as pd
import pytest

REPO = pathlib.Path(__file__).resolve().parents[2]
RULES = ["library_metrics", "marker_scores", "tximport", "deseq2_init", "deseq2_results", "label_shuffle", "wgcna",
         "axis_deseq2", "axis_wgcna", "axis_file", "convergence"]


USE_CONDA = os.environ.get("PIPELINE_TEST_USE_CONDA") == "1"
CONDA_ARGS = []
if USE_CONDA:
    CONDA_ARGS = ["--use-conda", "--conda-prefix",
                  os.environ.get("PIPELINE_TEST_CONDA_PREFIX", str(REPO / ".snakemake/conda"))]


def r_ready():
    try:
        return subprocess.run(
            ["Rscript", "-e", "library(DESeq2); library(tximport); library(WGCNA)"],
            capture_output=True).returncode == 0
    except FileNotFoundError:
        return False


pytestmark = pytest.mark.skipif(not USE_CONDA and not r_ready(),
                                reason="R with DESeq2, tximport and WGCNA not found")


def failed_logs(workdir):
    """The end of every rule log, for the message of a failed run."""
    parts = []
    for log in sorted(pathlib.Path(workdir).glob("logs/**/*.log")):
        text = log.read_text(errors="replace")
        if "Error" in text or "error" in text:
            parts.append(f"\n--- {log.relative_to(workdir)}\n{text[-1500:]}")
    return "".join(parts)[-8000:]


def run(workdir, fixture_args, contrasts, targets=None, cores=2):
    subprocess.run([sys.executable, str(REPO / "tests/fixtures/make_fixture.py"),
                    "--out", str(workdir), *fixture_args], check=True, capture_output=True)
    targets = targets or [f"results/main/convergence/{c}.convergence.tsv" for c in contrasts]
    done = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(REPO / "workflow/Snakefile"),
         "--directory", str(workdir), "--cores", str(cores), *CONDA_ARGS,
         "--allowed-rules", *RULES, "--", *targets],
        capture_output=True, text=True)
    assert done.returncode == 0, (done.stdout[-3000:] + done.stderr[-6000:] + failed_logs(workdir))


def planned(workdir, contrasts):
    """What a new invocation would run in a finished working folder."""
    targets = [f"results/main/convergence/{c}.convergence.tsv" for c in contrasts]
    done = subprocess.run(
        [sys.executable, "-m", "snakemake", "-n", "-s", str(REPO / "workflow/Snakefile"),
         "--directory", str(workdir), "--cores", "1", *CONDA_ARGS,
         "--allowed-rules", *RULES, "--", *targets],
        capture_output=True, text=True)
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    return done.stdout + done.stderr


def job_counts(plan):
    """Rule name and number of jobs from the table of a dry run."""
    table = re.search(r"^job +count\n-+ +-+\n((?:\S+ +\d+\n)+)", plan, re.M)
    assert table, plan[-2000:]
    counts = {name: int(n) for name, n in (line.split() for line in table.group(1).splitlines())}
    counts.pop("total", None)
    return counts


def modeled_genes(workdir, analysis="main"):
    log = (workdir / f"logs/{analysis}/deseq2/init.log").read_text()
    return int(re.search(r"genes after filtering: (\d+)", log).group(1))


def block(gene_ids):
    return gene_ids.str[-5:].astype(int)


@pytest.fixture(scope="module")
def large(tmp_path_factory):
    workdir = tmp_path_factory.mktemp("eight_per_group")
    run(workdir, ["--design", "~ sex + condition", "--sex-contrast"],
        ["treated_vs_control", "F_vs_M"])
    return workdir


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    workdir = tmp_path_factory.mktemp("three_per_group")
    run(workdir, ["--n-per-group", "3"], ["treated_vs_control"], cores=1)
    return workdir


def results(workdir, contrast="treated_vs_control", analysis="main"):
    return pd.read_csv(workdir / f"results/{analysis}/deseq2/{contrast}.results.tsv", sep="\t")


def test_results_table_holds_every_modeled_gene(large, small):
    for workdir in (large, small):
        table = results(workdir)
        assert len(table) == modeled_genes(workdir)
        assert table["gene_id"].is_unique
        assert {"stat", "padj_status", "log2FoldChange_unshrunk"} <= set(table.columns)


def test_a_count_outlier_keeps_its_row_and_its_reason(small):
    table = results(small)
    row = table[table["gene_id"] == "ENSMUSG00000000300"].iloc[0]
    assert pd.isna(row["padj"]) and pd.isna(row["pvalue"])
    assert row["padj_status"] == "count_outlier"


def test_a_gene_with_a_zero_p_value_has_a_finite_statistic(large):
    row = results(large).set_index("gene_id").loc["ENSMUSG00000000270"]
    assert row["pvalue"] == 0
    assert row["stat"] > 30


def test_hubs_come_from_modules_associated_with_the_contrast(large):
    hub = pd.read_csv(large / "results/main/convergence/treated_vs_control.axis.HUB.tsv", sep="\t")
    b = block(hub["gene_id"])
    assert ((b < 80).sum()) >= 60
    assert ((b >= 80) & (b < 240)).sum() == 0

    hub_sex = pd.read_csv(large / "results/main/convergence/F_vs_M.axis.HUB.tsv", sep="\t")
    b = block(hub_sex["gene_id"])
    assert ((b >= 160) & (b < 240)).sum() >= 60
    assert (b < 160).sum() == 0


def test_module_trait_table_is_corrected_across_modules(large):
    trait = pd.read_csv(large / "results/main/wgcna/treated_vs_control.HUB.module_trait.tsv", sep="\t")
    assert "grey" not in set(trait["module"])
    assert (trait["padj"] >= trait["p"]).all()
    prov = json.loads((large / "results/main/convergence/treated_vs_control.axis.HUB.provenance.json").read_text())
    assert prov["design"] == "~sex + condition"
    assert prov["n_modules_associated"] == int((trait["padj"] < 0.05).sum())


def test_network_records_its_soft_threshold(large):
    prov = json.loads((large / "results/main/wgcna/provenance.json").read_text())
    assert prov["skipped"] is False
    assert prov["scale_free_r2_cut"] == 0.8
    fit = pd.read_csv(large / "results/main/wgcna/soft_threshold.tsv", sep="\t")
    assert prov["soft_power"] in set(fit["Power"])


def test_small_study_skips_the_network_and_says_so(small):
    prov = json.loads((small / "results/main/convergence/treated_vs_control.axis.HUB.provenance.json").read_text())
    assert prov["skipped"] is True
    assert "below the minimum" in prov["skip_reason"]
    conv = pd.read_csv(small / "results/main/convergence/treated_vs_control.convergence.tsv", sep="\t")
    assert not conv["HUB"].any()
    assert conv["DEG"].any()
    assert (conv["n_evidence"] >= 1).all()


def convergence(workdir, contrast="treated_vs_control", kind="convergence.tsv"):
    path = workdir / f"results/main/convergence/{contrast}.{kind}"
    if kind.endswith("json"):
        return json.loads(path.read_text())
    return pd.read_csv(path, sep="\t")


def test_a_known_overlap_is_detected_and_a_chance_overlap_is_not(large):
    overlap = convergence(large, kind="overlap.tsv").set_index("axis")
    known = overlap.loc["KNOWN"]
    assert known["reference"] == "DEG"
    assert known["n_universe"] <= 1000
    assert known["n_both"] >= 25
    assert known["odds_ratio"] > 5
    assert known["padj"] < 1e-6

    tenth = overlap.loc["TENTH"]
    assert tenth["n_universe"] == results(large)["padj"].notna().sum()
    assert 0.3 < tenth["odds_ratio"] < 3
    assert tenth["p_greater"] > 0.01


def test_genes_without_an_ortholog_are_not_evaluable_on_a_human_axis(large):
    prov = convergence(large, kind="provenance.json")
    known = next(a for a in prov["axes"] if a["name"] == "KNOWN")
    assert known["status"] == "ok"
    assert known["n_evaluable"] <= 1000
    assert known["n_one_to_many"] == 10
    assert prov["ortholog_tables"][0]["gprofiler_version"] == "fixture"

    table = convergence(large)
    states = table.set_index("gene_id")["KNOWN_state"]
    unmapped = [g for g in states.index if int(g[-5:]) >= 1000]
    assert unmapped and (states[unmapped] == "not_evaluable").all()


def test_a_gene_is_positive_through_its_second_ortholog(large):
    table = convergence(large).set_index("gene_id")
    row = table.loc["ENSMUSG00000000005"]
    assert row["KNOWN_state"] == "positive"
    assert bool(row["KNOWN_via_ortholog"])
    assert row["KNOWN_n_matches"] == 1


def test_every_reported_hit_has_its_row_in_the_matches_table(large):
    table = convergence(large)
    matches = convergence(large, kind="matches.tsv")
    first = matches[matches["match_rank"] == 1]
    for axis in ["DEG", "HUB", "KNOWN", "TENTH"]:
        positive = set(table.loc[table[axis], "gene_id"])
        assert positive == set(first.loc[first["axis"] == axis, "gene_id"])
        assert (table.loc[table[axis], f"{axis}_n_matches"] >= 1).all()
        assert (table.loc[~table[axis], f"{axis}_n_matches"] == 0).all()
    assert set(matches["gene_id"]) <= set(table["gene_id"])
    known = matches[(matches["axis"] == "KNOWN") & (matches["gene_id"] == "ENSMUSG00000000005")]
    assert list(known["key"]) == ["ENSG90000000005"]


def test_axis_states_and_counts_in_the_table(large, small):
    table = convergence(large)
    for axis in ("DEG", "HUB", "KNOWN", "TENTH"):
        assert set(table[f"{axis}_state"]) <= {"positive", "negative", "not_evaluable"}
        assert (table[axis] == (table[f"{axis}_state"] == "positive")).all()
    assert (table["n_evidence"] == table[["DEG", "HUB", "KNOWN", "TENTH"]].sum(axis=1)).all()

    prov = convergence(small, kind="provenance.json")
    hub = next(a for a in prov["axes"] if a["name"] == "HUB")
    assert hub["status"] == "skipped"
    assert set(convergence(small)["HUB_state"]) == {"axis_skipped"}
    assert "HUB" not in set(convergence(small, kind="overlap.tsv")["axis"])


@pytest.fixture(scope="module")
def by_sex(tmp_path_factory):
    workdir = tmp_path_factory.mktemp("analyses_by_sex")
    targets = [f"results/{a}/deseq2/treated_vs_control.results.tsv" for a in ("females", "males", "with_score")]
    targets += ["results/everyone/deseq2/pc_associations.tsv", "results/qc/library_metrics.tsv",
                "results/with_score/wgcna/modules.tsv",
                "results/with_score/deseq2/label_shuffle_summary.tsv"]
    run(workdir, ["--analyses-by-sex"], [], targets)
    return workdir


def samples_in(workdir, analysis):
    log = (workdir / f"logs/{analysis}/deseq2/init.log").read_text()
    return int(re.search(r"samples: (\d+)", log).group(1))


def test_each_analysis_models_its_own_samples(by_sex):
    assert samples_in(by_sex, "females") == 8
    assert samples_in(by_sex, "males") == 7
    assert samples_in(by_sex, "everyone") == 16
    counts = pd.read_csv(by_sex / "results/males/counts/gene_counts.tsv", sep="\t")
    assert "ctl_00" not in counts.columns and counts.shape[1] == 8
    for analysis in ("females", "males"):
        table = results(by_sex, analysis=analysis)
        assert len(table) == modeled_genes(by_sex, analysis)
        hits = table[table["padj"] < 0.05]
        b = block(hits["gene_id"])
        assert ((b >= 240) & (b <= 270)).sum() >= 15


def test_a_descriptive_analysis_fits_no_model_and_writes_no_results(by_sex):
    log = (by_sex / "logs/everyone/deseq2/init.log").read_text()
    assert "no model fit" in log
    assert not list((by_sex / "results/everyone/deseq2").glob("*.results.tsv"))
    scores = pd.read_csv(by_sex / "results/everyone/deseq2/pca_scores.tsv", sep="\t")
    assert len(scores) == 16 and {"PC1", "PC2"} <= set(scores.columns)


def test_components_are_screened_against_sample_and_library_variables(by_sex):
    table = pd.read_csv(by_sex / "results/everyone/deseq2/pc_associations.tsv", sep="\t")
    assert {"condition", "sex", "mapping_rate", "duplication_rate"} <= set(table["covariate"])
    assert "run" not in set(table["covariate"]) and "sample" not in set(table["covariate"])
    assert "q30_rate" not in set(table["covariate"])
    best = table.groupby("covariate")["p"].min()
    assert best["sex"] < 0.01 and best["condition"] < 0.05
    assert (table["padj"] >= table["p"]).all()


def test_library_metrics_cover_every_library(by_sex):
    metrics = pd.read_csv(by_sex / "results/qc/library_metrics.tsv", sep="\t")
    assert len(metrics) == 16
    assert metrics["mapping_rate"].between(0.79, 0.81).all()
    assert metrics["decoy_fraction"].between(0.049, 0.051).all()
    assert (metrics["rrna_fraction"] > 0).all()


def test_a_sporadic_gene_is_left_out_of_the_test(large):
    row = results(large).set_index("gene_id").loc["ENSMUSG00000000310"]
    assert row["padj_status"] == "low_detection"
    assert pd.isna(row["padj"]) and not pd.isna(row["pvalue"])
    assert row["n_detected_numerator"] == 3 and row["n_detected_denominator"] == 0
    assert row["test"] == "wald" and not row["zero_in_one_group"]


def test_a_gene_at_zero_in_one_group_gets_a_likelihood_ratio_test(large):
    table = results(large)
    switch = table.set_index("gene_id").loc["ENSMUSG00000000311"]
    assert switch["test"] == "lrt" and switch["zero_in_one_group"]
    assert switch["padj_status"] == "tested" and switch["padj"] < 0.05 and switch["stat"] > 0
    assert switch["pvalue"] == pytest.approx(switch["detection_p"]) and switch["lrt_pvalue"] < switch["pvalue"]
    assert table.loc[table["test"] == "wald", "lrt_pvalue"].isna().all()
    assert pd.isna(switch["log2FoldChange"]) and switch["log2FoldChange_unshrunk"] > 5
    assert switch["n_detected_numerator"] == 8 and switch["n_detected_denominator"] == 0
    assert 1e-4 < switch["detection_p"] < 2e-4
    assert table.loc[~table["zero_in_one_group"], "detection_p"].isna().all()
    assert (table.loc[~table["zero_in_one_group"], "test"] == "wald").all()
    tested = table[table["padj"].notna()]
    order = tested["pvalue"].rank(method="max")
    raw = tested["pvalue"] * len(tested) / order
    assert (tested["padj"] <= raw + 1e-12).all()
    log = (large / "logs/main/deseq2/treated_vs_control.log").read_text()
    assert "tested by likelihood ratio: " in log
    kept = results(large)
    assert (kept.loc[kept["padj_status"] == "tested", ["n_detected_numerator", "n_detected_denominator"]].sum(axis=1) >= 6).all()


def test_a_marker_panel_is_scored_and_usable_in_a_design(by_sex):
    scores = pd.read_csv(by_sex / "results/males/counts/marker_scores.tsv", sep="\t")
    assert list(scores.columns) == ["sample", "module_b"] and len(scores) == 7
    log = (by_sex / "logs/males/deseq2/treated_vs_control.log").read_text()
    assert "detection rule" in log
    table = results(by_sex, analysis="males")
    b = block(table.loc[table["padj"] < 0.05, "gene_id"])
    assert ((b >= 240) & (b <= 270)).sum() >= 10
    screen = pd.read_csv(by_sex / "results/everyone/deseq2/pc_associations.tsv", sep="\t")
    assert "module_b" in set(screen["covariate"])


def test_shrunken_fold_changes_reach_the_table(by_sex):
    log = (by_sex / "logs/females/deseq2/treated_vs_control.log").read_text()
    assert "shrinkage: normal" in log
    table = results(by_sex, analysis="females")
    tested = table[(table["padj_status"] == "tested") & (table["test"] == "wald")]
    assert tested["log2FoldChange"].notna().all()
    assert table.loc[table["test"] == "lrt", "log2FoldChange"].isna().all()
    assert (tested["log2FoldChange"].abs() <= tested["log2FoldChange_unshrunk"].abs() + 1e-6).mean() > 0.9
    assert table.loc[table["padj_status"] == "low_detection", "log2FoldChange"].isna().all()


def test_a_gene_carried_by_one_library_is_flagged(by_sex, large):
    table = results(by_sex, analysis="with_score").set_index("gene_id")
    row = table.loc["ENSMUSG00000000312"]
    assert row["padj_status"] == "tested" and row["pvalue"] < 0.05
    assert row["cooks_outlier"] and row["max_cooks_sample"] == "trt_08"
    assert row["top_sample_share"] > 0.8
    others = table[(table["padj_status"] == "tested") & (table.index != "ENSMUSG00000000312")]
    assert others["cooks_outlier"].mean() < 0.02
    assert others["top_sample_share"].between(0, 1).all()
    log = (by_sex / "logs/with_score/deseq2/treated_vs_control.log").read_text()
    assert "Cook's distance above" in log
    few = results(by_sex, analysis="males").set_index("gene_id").loc["ENSMUSG00000000312"]
    assert few["top_sample_share"] > 0.8 and few["max_cooks_sample"] == "trt_08"
    factors_only = results(large).set_index("gene_id").loc["ENSMUSG00000000312"]
    assert factors_only["padj_status"] == "count_outlier" and factors_only["cooks_outlier"]


def test_the_network_leaves_out_a_covariate_of_the_design(by_sex, large):
    provenance = json.loads((by_sex / "results/with_score/wgcna/provenance.json").read_text())
    assert provenance["removed_terms"] == ["module_b"]
    modules = pd.read_csv(by_sex / "results/with_score/wgcna/modules.tsv", sep="\t")
    module_b = modules[block(modules["gene_id"]).between(80, 159)]
    assert len(module_b) > 60
    assert module_b["module"].value_counts(normalize=True).iloc[0] < 0.7
    unadjusted = json.loads((large / "results/main/wgcna/provenance.json").read_text())
    assert unadjusted["removed_terms"] == []
    kept = pd.read_csv(large / "results/main/wgcna/modules.tsv", sep="\t")
    kept_b = kept[block(kept["gene_id"]).between(80, 159)]
    assert kept_b["module"].value_counts(normalize=True).iloc[0] > 0.9


def test_shuffled_labels_are_refitted_and_compared(by_sex, large):
    table = pd.read_csv(by_sex / "results/with_score/deseq2/label_shuffle.tsv", sep="\t")
    assert list(table["labels"]) == ["real", "shuffle1", "shuffle2", "shuffle3"]
    assert table["note"].isna().all()
    real_table = results(by_sex, analysis="with_score")
    assert table.loc[0, "hits"] == (real_table["padj"] < 0.05).sum()
    summary = pd.read_csv(by_sex / "results/with_score/deseq2/label_shuffle_summary.tsv", sep="\t")
    assert list(summary["contrast"]) == ["treated_vs_control"]
    assert (summary["shuffles"] == 3).all()
    assert (summary["max_hits_shuffled"] < summary["hits_real"]).all()
    assert (summary["share_at_least_real"] == 0.25).all()
    assert not (large / "results/main/deseq2/label_shuffle_summary.tsv").exists()


def test_a_second_invocation_has_nothing_to_do(large):
    # A script path passed as a parameter changes at every invocation and
    # would repeat the step and everything after it.
    assert "Nothing to be done" in planned(large, ["treated_vs_control", "F_vs_M"])


def test_a_changed_axis_table_rebuilds_its_axis_only(small):
    before = planned(small, ["treated_vs_control"])
    assert "Nothing to be done" in before
    table = small / "resources/fixture/every_tenth_mouse.tsv"
    rows = table.read_text().splitlines()
    table.write_text("\n".join(rows[:-1]) + "\n")
    try:
        after = planned(small, ["treated_vs_control"])
    finally:
        table.write_text("\n".join(rows) + "\n")
    assert job_counts(after) == {"axis_file": 1, "convergence": 1}
    rebuilt = re.findall(r"rule axis_file:\n(?:.*\n)*?\s+output: (\S+)", after)
    assert rebuilt == ["resources/annotation/axis.TENTH.tsv,"]


@pytest.fixture(scope="module")
def split(tmp_path_factory):
    workdir = tmp_path_factory.mktemp("split_runs")
    run(workdir, ["--design", "~ sex + condition", "--sex-contrast", "--split-runs"], [],
        ["results/main/deseq2/treated_vs_control.results.tsv", "results/main/deseq2/F_vs_M.results.tsv"])
    return workdir


def test_runs_of_one_sample_give_the_tables_of_the_unsplit_sample(split, large):
    sheet = pd.read_csv(split / "config/samples.tsv", sep="\t")
    assert len(sheet) == 21 and sheet["sample"].nunique() == 16
    assert len(pd.read_csv(large / "config/samples.tsv", sep="\t")) == 16

    merged = pd.read_csv(split / "results/main/counts/gene_counts.tsv", sep="\t")
    whole = pd.read_csv(large / "results/main/counts/gene_counts.tsv", sep="\t")
    assert list(merged.columns) == ["gene_id"] + list(sheet["sample"].drop_duplicates())
    pd.testing.assert_frame_equal(merged, whole, check_exact=False, rtol=1e-9, atol=1e-6)

    merged_tpm = pd.read_csv(split / "results/main/counts/gene_tpm.tsv", sep="\t")
    whole_tpm = pd.read_csv(large / "results/main/counts/gene_tpm.tsv", sep="\t")
    pd.testing.assert_frame_equal(merged_tpm, whole_tpm, check_exact=False, rtol=1e-9, atol=2e-3)

    assert samples_in(split, "main") == 16 and modeled_genes(split) == modeled_genes(large)
    for contrast in ("treated_vs_control", "F_vs_M"):
        pd.testing.assert_frame_equal(results(split, contrast), results(large, contrast),
                                      check_exact=False, rtol=1e-6, atol=1e-12)


def test_library_metrics_stay_per_run_and_reach_the_screen_per_sample(split, large):
    sheet = pd.read_csv(split / "config/samples.tsv", sep="\t")
    metrics = pd.read_csv(split / "results/qc/library_metrics.tsv", sep="\t")
    assert list(metrics["run"]) == list(sheet["run"])
    log = (split / "logs/main/deseq2/init.log").read_text()
    assert "differ between runs of one sample: spots" in log

    screen = pd.read_csv(split / "results/main/deseq2/pc_associations.tsv", sep="\t")
    assert "spots" not in set(screen["covariate"])
    assert (screen["n"] == 16).all()
    whole = pd.read_csv(large / "results/main/deseq2/pc_associations.tsv", sep="\t")
    keys = ["covariate", "component"]
    both = screen.merge(whole, on=keys, suffixes=("_split", "_whole"))
    for covariate, tolerance in (("condition", 1e-9), ("sex", 1e-9), ("duplication_rate", 1e-9), ("read_pairs", 1e-4)):
        rows = both[both["covariate"] == covariate]
        assert len(rows) == 5
        assert (rows["r_squared_split"] - rows["r_squared_whole"]).abs().max() < tolerance


GOLDEN_TABLES = [("large", "main", "treated_vs_control"), ("large", "main", "F_vs_M"),
                 ("small", "main", "treated_vs_control"), ("by_sex", "females", "treated_vs_control"),
                 ("by_sex", "males", "treated_vs_control"), ("by_sex", "with_score", "treated_vs_control")]


@pytest.mark.parametrize("fixture, analysis, contrast", GOLDEN_TABLES)
def test_the_results_tables_equal_the_golden_tables(request, fixture, analysis, contrast):
    workdir = request.getfixturevalue(fixture)
    golden_tables.check(workdir / f"results/{analysis}/deseq2/{contrast}.results.tsv",
                        f"salmon_fixture/{fixture}.{analysis}.{contrast}")

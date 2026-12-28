"""Run the workflow on the simulated study and on the study without effects.

The contrasts are of the three-string form. The slope that differs between
treatments is a planted effect that no such contrast tests: its genes must
stay out of the treatment list, because their treatment effect is zero at the
mean score.
"""

import subprocess
import sys

import pandas as pd
import pytest
from test_workflow import CONDA_ARGS, REPO, USE_CONDA, failed_logs, r_ready

pytestmark = pytest.mark.skipif(not USE_CONDA and not r_ready(),
                                reason="R with DESeq2, tximport and WGCNA not found")
CONTRASTS = ["treated_vs_control", "high_vs_low", "F_vs_M"]
RULES = ["library_metrics", "marker_scores", "tximport", "deseq2_init", "deseq2_results", "wgcna",
         "axis_deseq2", "axis_wgcna", "convergence"]


def run(workdir, args, targets):
    subprocess.run([sys.executable, str(REPO / "tests/fixtures/sim_study/generate.py"),
                    "--workdir", str(workdir), *args], check=True, capture_output=True)
    done = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(REPO / "workflow/Snakefile"), "--directory", str(workdir),
         "--cores", "2", *CONDA_ARGS, "--allowed-rules", *RULES, "--", *targets],
        capture_output=True, text=True)
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-6000:] + failed_logs(workdir)
    return workdir


@pytest.fixture(scope="module")
def study(tmp_path_factory):
    return run(tmp_path_factory.mktemp("sim_study"), [],
               [f"results/main/convergence/{c}.convergence.tsv" for c in CONTRASTS]
               + ["results/adjusted/deseq2/treated_vs_control.results.tsv"])


@pytest.fixture(scope="module")
def null(tmp_path_factory):
    return run(tmp_path_factory.mktemp("sim_null"), ["--null"],
               [f"results/main/deseq2/{c}.results.tsv" for c in CONTRASTS])


def truth(name="truth_genes", kind="sim_study"):
    return pd.read_csv(REPO / f"tests/fixtures/{kind}/{name}.tsv", sep="\t")


def results(workdir, contrast, analysis="main"):
    table = pd.read_csv(workdir / f"results/{analysis}/deseq2/{contrast}.results.tsv", sep="\t")
    return table.merge(truth()[["gene_id", "gene_set"]], on="gene_id", validate="one_to_one")


@pytest.mark.parametrize("contrast, up, down", [
    ("treated_vs_control", {"treatment_up", "nuisance", "zero_in_control"}, {"treatment_down"}),
    ("high_vs_low", {"slope_up", "slope_diff_pos"}, {"slope_down", "slope_diff_neg"}),
    ("F_vs_M", {"sex_up"}, {"sex_down"}),
])
def test_each_contrast_finds_the_sets_that_differ_between_its_groups(study, contrast, up, down):
    table = results(study, contrast)
    hit = table["padj"] < 0.05
    for sets, direction in ((up, 1), (down, -1)):
        planted = table["gene_set"].isin(sets)
        assert hit[planted].mean() > 0.95
        assert (table.loc[planted & hit, "stat"] * direction > 0).all()
    other = ~table["gene_set"].isin(up | down)
    assert (hit & other).sum() <= 0.1 * hit.sum()


def test_the_tissue_signature_leaves_the_list_when_its_score_is_in_the_model(study):
    table = results(study, "treated_vs_control", "adjusted")
    hit = table["padj"] < 0.05
    assert not hit[table["gene_set"] == "nuisance"].any()
    assert hit[table["gene_set"].isin(["treatment_up", "treatment_down"])].mean() > 0.95


def test_the_marker_scores_name_the_carriers_and_the_outlier(study):
    scores = pd.read_csv(study / "results/main/counts/marker_scores.tsv", sep="\t").set_index("sample")
    samples = truth("truth_samples").set_index("sample")
    assert set(scores["choroid_plexus"].nlargest(8).index) == set(samples.index[samples["carrier"]])
    assert scores["blood"].idxmax() == samples.index[samples["outlier"]][0]
    assert scores["blood"].max() > 4 * scores["blood"].nlargest(2).iloc[1]


def test_the_gene_at_zero_in_the_controls_gets_the_likelihood_ratio_test(study):
    table = results(study, "treated_vs_control")
    lrt = table[table["test"] == "lrt"]
    assert list(lrt["gene_set"]) == ["zero_in_control"]
    assert lrt["zero_in_one_group"].all() and (lrt["padj"] < 0.05).all()


def test_each_latent_factor_makes_one_module(study):
    modules = pd.read_csv(study / "results/main/wgcna/modules.tsv", sep="\t").merge(truth(), on="gene_id")
    home = {}
    for name in ("slope_diff_pos", "slope_diff_neg", "latent_only"):
        share = modules.loc[modules["gene_set"] == name, "module"].value_counts(normalize=True)
        assert share.iloc[0] > 0.9 and share.index[0] != "grey"
        home[name] = share.index[0]
    assert len(set(home.values())) == 3
    trait = {c: pd.read_csv(study / f"results/main/wgcna/{c}.HUB.module_trait.tsv", sep="\t").set_index("module")
             for c in CONTRASTS}
    assert (trait["treated_vs_control"].loc[list(home.values()), "padj"] > 0.05).all()
    assert trait["high_vs_low"].loc[home["slope_diff_pos"], "estimate"] > 0
    assert trait["high_vs_low"].loc[home["slope_diff_neg"], "estimate"] < 0
    assert (trait["high_vs_low"].loc[[home["slope_diff_pos"], home["slope_diff_neg"]], "padj"] < 0.05).all()
    assert trait["high_vs_low"].loc[home["latent_only"], "padj"] > 0.05


@pytest.mark.parametrize("contrast", CONTRASTS)
def test_the_study_without_effects_gives_almost_no_genes(null, contrast):
    table = pd.read_csv(null / f"results/main/deseq2/{contrast}.results.tsv", sep="\t")
    assert (table["padj"] < 0.05).sum() <= 5
    assert 0.03 < (table["pvalue"] < 0.05).mean() < 0.07

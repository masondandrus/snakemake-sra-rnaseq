"""The committed simulated studies are what their generator writes, and the
counts hold the effects that the truth tables state."""
import gzip
import importlib.util
import pathlib
import zlib

import numpy as np
import pandas as pd
import pytest
import yaml

FIXTURES = pathlib.Path(__file__).resolve().parents[1] / "fixtures"
FOLDERS = {"study": FIXTURES / "sim_study", "null": FIXTURES / "sim_null"}
EFFECTS = ["log2_treatment_at_mean_score", "log2_slope_control", "log2_slope_treated",
           "log2_slope_difference", "log2_female_vs_male"]


@pytest.fixture(scope="module")
def generator():
    spec = importlib.util.spec_from_file_location("sim_study_generate", FOLDERS["study"] / "generate.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module", params=["study", "null"])
def regenerated(request, generator):
    return FOLDERS[request.param], generator.files(generator.simulate(null=request.param == "null"))


def load(kind):
    folder = FOLDERS[kind]
    return {name: pd.read_csv(folder / file, sep="\t") for name, file in [
        ("samples", "samples.tsv"), ("counts", "counts.tsv.gz"), ("genes", "truth_genes.tsv"),
        ("truth", "truth_samples.tsv"), ("sets", "gene_sets.tsv")]}


@pytest.fixture(scope="module")
def study():
    return load("study")


@pytest.fixture(scope="module")
def null():
    return load("null")


def content(name, data):
    return gzip.decompress(data) if name.endswith(".gz") else data


def test_regenerating_gives_the_content_of_every_committed_file(regenerated):
    folder, new = regenerated
    committed = {p.name for p in folder.iterdir() if p.is_file()}
    assert committed - {"generate.py", "config.yaml"} == set(new)
    for name, data in new.items():
        assert content(name, data) == content(name, (folder / name).read_bytes()), name


def test_regenerating_gives_the_committed_files_byte_for_byte(regenerated):
    folder, new = regenerated
    differing = [name for name, data in new.items() if data != (folder / name).read_bytes()]
    if differing == ["counts.tsv.gz"]:
        pytest.skip(f"zlib {zlib.ZLIB_RUNTIME_VERSION} compresses the counts to other bytes; "
                    "test_regenerating_gives_the_content_of_every_committed_file compares the contents")
    assert not differing


def test_the_two_studies_share_their_settings_and_their_shape(study, null):
    configs = [yaml.safe_load((folder / "config.yaml").read_text()) for folder in FOLDERS.values()]
    assert configs[0] == configs[1]
    for name in study:
        assert study[name].shape == null[name].shape and list(study[name]) == list(null[name]), name
    pd.testing.assert_frame_equal(study["sets"], null["sets"])


@pytest.mark.parametrize("kind", ["study", "null"])
def test_the_design_is_balanced_and_litters_lie_within_a_treatment(kind):
    data = load(kind)
    sheet = data["samples"]
    assert len(sheet) == 48 and sheet["sample"].is_unique and sheet["run"].is_unique
    assert (sheet.groupby(["sex", "treatment", "score_group"]).size() == 6).all()
    assert sheet.groupby(["sex", "treatment", "score_group"]).ngroups == 8
    litters = sheet.groupby("litter")
    assert litters.ngroups == 16 and (litters.size() == 3).all()
    assert (litters["treatment"].nunique() == 1).all()
    low, high = (sheet.loc[sheet["score_group"] == g, "score"] for g in ("low", "high"))
    assert low.max() < 20 < high.min()
    means = sheet.groupby("treatment")["score"].mean()
    assert abs(means["treated"] - means["control"]) < 0.001
    assert list(data["counts"].columns[1:]) == list(sheet["sample"]) == list(data["truth"]["sample"])
    sizes = data["counts"].iloc[:, 1:].sum()
    assert sizes.max() / sizes.min() > 2


def test_the_truth_table_holds_every_planted_part(study):
    genes = study["genes"].set_index("gene_id")
    assert len(genes) == 2000 and genes["gene_symbol"].is_unique
    by_set = genes.groupby("gene_set")
    signs = np.sign(by_set[EFFECTS].agg(["min", "max"]))
    expected = {"treatment_up": (0, 1), "treatment_down": (0, -1), "sex_up": (4, 1), "sex_down": (4, -1),
                "slope_diff_pos": (3, 1), "slope_diff_neg": (3, -1), "slope_up": (1, 1), "slope_down": (1, -1)}
    for name, row in signs.iterrows():
        nonzero = {effect for effect in EFFECTS if (row[effect] != 0).any()}
        if name not in expected:
            assert not nonzero, name
            continue
        effect, sign = EFFECTS[expected[name][0]], expected[name][1]
        assert (row[effect] == sign).all(), name
        also = {"slope_diff_pos": {"log2_slope_treated"}, "slope_diff_neg": {"log2_slope_treated"},
                "slope_up": {"log2_slope_treated"}, "slope_down": {"log2_slope_treated"}}
        assert nonzero == {effect} | also.get(name, set()), name
    assert set(genes.loc[genes["factor"] > 0, "gene_set"]) == {"slope_diff_pos", "slope_diff_neg", "latent_only"}
    assert set(genes.loc[genes["nuisance_loading"] != 0, "gene_set"]) == {"nuisance"}

    counts = study["counts"].set_index("gene_id")
    treated = (study["samples"]["treatment"] == "treated").to_numpy()
    switch = genes.index[genes["zero_in_control"]]
    assert len(switch) == 1
    values = counts.loc[switch[0]].to_numpy()
    assert (values[~treated] == 0).all() and (values[treated] >= 10).all()

    truth = study["truth"]
    assert truth["carrier"].sum() == 8 and treated[truth["carrier"]].all()
    assert truth["outlier"].sum() == 1 and not treated[truth["outlier"]].any()


def estimates(data):
    """Ordinary least squares on log2 counts, with the coefficients that the truth table names."""
    sheet, truth = data["samples"], data["truth"]
    genes = data["genes"].set_index("gene_id")
    counts = data["counts"].set_index("gene_id")
    kept = genes.index[(genes["log2_base_mean"] > 5) & ~genes["zero_in_control"]]
    y = np.log2(counts.loc[kept].to_numpy() / truth["library_factor"].to_numpy() + 0.5)
    treated = (sheet["treatment"] == "treated").to_numpy(float)
    score = (sheet["score"] - sheet["score"].mean()).to_numpy()
    x = np.column_stack([treated, score, treated * score, (sheet["sex"] == "F").to_numpy(float),
                         truth["contamination"], truth["outlier"].to_numpy(float), np.ones(len(sheet))])
    beta = np.linalg.lstsq(x, y.T, rcond=None)[0]
    names = ["log2_treatment_at_mean_score", "log2_slope_control", "log2_slope_difference", "log2_female_vs_male"]
    return pd.DataFrame(beta[:4].T, index=kept, columns=names), genes.loc[kept]


def test_the_counts_hold_the_planted_effects(study):
    fitted, genes = estimates(study)
    for effect in fitted.columns:
        planted = genes[effect] != 0
        slope = np.polyfit(genes.loc[planted, effect], fitted.loc[planted, effect], 1)[0]
        assert 0.95 < slope < 1.05, effect
        assert np.corrcoef(genes.loc[planted, effect], fitted.loc[planted, effect])[0, 1] > 0.97, effect
        size = genes.loc[planted, effect].abs().median()
        assert fitted.loc[~planted, effect].abs().median() < 0.12 * size, effect


def test_the_treatment_effect_changes_sign_with_the_score(study):
    fitted, genes = estimates(study)
    sheet = study["samples"]
    centered = sheet["score"] - sheet["score"].mean()
    at = {g: centered[sheet["score_group"] == g].mean() for g in ("low", "high")}
    for name, sign in (("slope_diff_pos", 1), ("slope_diff_neg", -1)):
        rows = fitted[genes["gene_set"] == name]
        effect = {g: rows["log2_treatment_at_mean_score"] + rows["log2_slope_difference"] * at[g] for g in at}
        assert (np.sign(effect["high"]) == sign).all() and (np.sign(effect["low"]) == -sign).all()


def test_the_traits_follow_what_the_study_plants(study, null):
    def correlations(data):
        sheet = data["samples"]
        arms = {t: rows["score"].corr(rows["trait_score"]) for t, rows in sheet.groupby("treatment")}
        return arms["treated"], arms["control"], sheet["trait_sex"].corr((sheet["sex"] == "F").astype(float))
    treated, control, sex = correlations(study)
    assert treated > 0.8 and abs(control) < 0.4 and sex > 0.6
    assert all(abs(r) < 0.45 for r in correlations(null))


def test_the_study_without_effects_plants_none(null):
    genes, truth, sheet = null["genes"], null["truth"], null["samples"]
    assert (genes[EFFECTS + ["outlier_loading"]] == 0).all().all()
    assert not genes["zero_in_control"].any() and not truth["outlier"].any()
    carriers = sheet[truth["carrier"]]
    assert (carriers.groupby(["sex", "treatment", "score_group"]).size() == 1).all() and len(carriers) == 8

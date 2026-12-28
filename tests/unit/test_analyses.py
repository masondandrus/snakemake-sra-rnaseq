import pandas as pd
import pytest

from analyses import resolve_analyses


def sheet():
    rows = []
    for region in ("BLA", "NAc"):
        for i in range(8):
            rows.append({"run": f"SRR{region}{i}", "sample": f"{region}_{i}", "region": region,
                         "mouse": str(i), "group": "drug" if i % 2 else "saline"})
    return pd.DataFrame(rows)


BASE = {"deseq2": {"design": "~ group", "min_count": 10, "min_samples": 3, "alpha": 0.05,
                   "lfc_shrink": "none", "pca_group": "group"},
        "contrasts": {"drug_vs_saline": ["group", "drug", "saline"]}}


def test_no_analyses_block_gives_one_analysis_named_main():
    resolved = resolve_analyses(BASE, sheet())
    assert list(resolved) == ["main"]
    assert len(resolved["main"]["runs"]) == 16
    assert resolved["main"]["contrasts"] == {"drug_vs_saline": ["group", "drug", "saline"]}


def test_each_analysis_takes_its_subset_and_inherits_settings():
    config = dict(BASE, analyses={"BLA": {"subset": {"region": "BLA"}},
                                  "NAc": {"subset": {"region": ["NAc"]}, "min_samples": 4,
                                          "exclude": ["NAc_7"]}})
    resolved = resolve_analyses(config, sheet())
    assert resolved["BLA"]["samples"] == [f"BLA_{i}" for i in range(8)]
    assert resolved["NAc"]["samples"] == [f"NAc_{i}" for i in range(7)]
    assert resolved["BLA"]["min_samples"] == 3 and resolved["NAc"]["min_samples"] == 4
    assert resolved["NAc"]["design"] == "~ group"


def test_repeated_subjects_stop_a_model_without_a_subject_term():
    config = dict(BASE, subject_column="mouse")
    with pytest.raises(ValueError, match="more than one sample"):
        resolve_analyses(config, sheet())
    config["analyses"] = {"BLA": {"subset": {"region": "BLA"}}}
    assert list(resolve_analyses(config, sheet())) == ["BLA"]
    config["analyses"] = {"both": {"design": "~ mouse + region", "contrasts": {"r": ["region", "NAc", "BLA"]}}}
    assert list(resolve_analyses(config, sheet())) == ["both"]


def test_an_analysis_without_contrasts_is_descriptive():
    config = dict(BASE, subject_column="mouse",
                  analyses={"all_libraries": {"contrasts": {}, "design": "~ 1", "pca_group": "region"}})
    resolved = resolve_analyses(config, sheet())["all_libraries"]
    assert resolved["contrasts"] == {} and resolved["pca_group"] == "region"


@pytest.mark.parametrize("spec, message", [
    ({"subset": {"tissue": "BLA"}}, "not in the sample sheet"),
    ({"subset": {"region": "VTA"}}, "selects no samples"),
    ({"exclude": ["nobody"]}, "not in the analysis"),
    ({"design": "~ batch + group"}, "neither sample-sheet columns"),
    ({"contrasts": {"x": ["group", "heroin", "saline"]}}, "no sample has"),
    ({"contrasts": {"x": ["region", "NAc", "BLA"]}}, "not in the design"),
    ({"contrasts": {"x": ["group", "drug"]}}, "numerator, denominator"),
])
def test_configuration_errors_name_the_problem(spec, message):
    with pytest.raises(ValueError, match=message):
        resolve_analyses(dict(BASE, analyses={"a": spec}), sheet())


def test_reserved_and_malformed_names_are_refused():
    for name in ("salmon", "qc", "has space", "a/b"):
        with pytest.raises(ValueError, match="not usable"):
            resolve_analyses(dict(BASE, analyses={name: {}}), sheet())


def test_a_marker_panel_may_appear_in_the_design_and_must_not_shadow_a_column():
    config = dict(BASE, marker_panels={"choroid": ["Ttr", "Folr1"]},
                  analyses={"a": {"design": "~ choroid + group"}})
    resolved = resolve_analyses(config, sheet())["a"]
    assert resolved["design"] == "~ choroid + group"
    assert resolved["contrast_detection"] == 0.75
    with pytest.raises(ValueError, match="collide"):
        resolve_analyses(dict(BASE, marker_panels={"region": ["Ttr", "Folr1"]}), sheet())
    with pytest.raises(ValueError, match="between 0 and 1"):
        resolve_analyses(dict(BASE, analyses={"a": {"contrast_detection": 3}}), sheet())


def test_a_library_metric_may_appear_in_the_design():
    config = dict(BASE, analyses={"a": {"design": "~ insert_size_peak + group"}})
    assert resolve_analyses(config, sheet())["a"]["design"] == "~ insert_size_peak + group"


def test_label_shuffles_default_to_zero_and_are_checked():
    assert resolve_analyses(BASE, sheet())["main"]["label_shuffles"] == 0
    config = dict(BASE, deseq2=dict(BASE["deseq2"], label_shuffles=5),
                  analyses={"a": {"subset": {"region": "BLA"}},
                            "b": {"subset": {"region": "NAc"}, "label_shuffles": 2},
                            "c": {"contrasts": {}, "design": "~ 1"}})
    resolved = resolve_analyses(config, sheet())
    assert [resolved[name]["label_shuffles"] for name in "abc"] == [5, 2, 0]
    for bad in (-1, 2.5, "many", True):
        with pytest.raises(ValueError, match="label_shuffles"):
            resolve_analyses(dict(BASE, analyses={"a": {"label_shuffles": bad}}), sheet())


def test_label_shuffles_stop_for_a_design_with_the_subject_term():
    config = dict(BASE, subject_column="mouse",
                  deseq2=dict(BASE["deseq2"], design="~ mouse + region", label_shuffles=3),
                  contrasts={"r": ["region", "BLA", "NAc"]})
    with pytest.raises(ValueError, match="within subjects"):
        resolve_analyses(config, sheet())


def test_a_numeric_design_column_must_be_declared():
    samples = sheet().assign(batch=[str(i % 3 + 1) for i in range(16)], dose=[str(0.5 * (i % 4)) for i in range(16)])
    config = dict(BASE, deseq2=dict(BASE["deseq2"], design="~ batch + group"))
    with pytest.raises(ValueError, match=r"\['batch'\] hold numbers.*numeric_columns"):
        resolve_analyses(config, samples)
    config["deseq2"]["numeric_columns"] = {"batch": "categorical"}
    resolved = resolve_analyses(config, samples)
    assert resolved["main"]["categorical"] == ["batch", "group"]
    config["deseq2"].update(design="~ batch + dose + group", numeric_columns={"batch": "categorical", "dose": "continuous"})
    assert resolve_analyses(config, samples)["main"]["categorical"] == ["batch", "group"]
    config["deseq2"]["numeric_columns"] = {"batch": "categorical", "dose": "continuous", "absent": "continuous"}
    with pytest.raises(ValueError, match="not in the sample sheet"):
        resolve_analyses(config, samples)


def test_text_columns_subject_and_contrast_factors_need_no_declaration():
    samples = sheet().assign(cohort=["c1", "c2"] * 8, level=["1", "2"] * 8)
    config = dict(BASE, deseq2=dict(BASE["deseq2"], design="~ cohort + mouse + level"), subject_column="mouse",
                  contrasts={"two_vs_one": ["level", "2", "1"]})
    resolved = resolve_analyses(config, samples)
    assert resolved["main"]["categorical"] == ["level"]


def test_panel_genes_are_listed_for_a_design_that_holds_the_panel():
    config = dict(BASE, marker_panels={"choroid": ["Ttr", "Kl"], "blood": ["Hba-a1", "Hbb-bs"]},
                  analyses={"plain": {}, "adjusted": {"design": "~ choroid + group"}})
    resolved = resolve_analyses(config, sheet())
    assert resolved["plain"]["panel_genes"] == []
    assert resolved["adjusted"]["panel_genes"] == ["Kl", "Ttr"]


def split_sheet():
    """BLA_0 and NAc_3 have two runs each; `spots` differs between the runs of a sample."""
    samples = sheet().assign(library_layout="PAIRED")
    extra = samples[samples["sample"].isin(["BLA_0", "NAc_3"])].assign(run=lambda d: d["run"] + "b")
    samples = pd.concat([samples, extra]).sort_values(["sample", "run"]).reset_index(drop=True)
    return samples.assign(spots=[str(100 + i) for i in range(len(samples))])


def test_a_sample_with_several_runs_keeps_its_runs_and_counts_once():
    config = dict(BASE, analyses={"BLA": {"subset": {"region": "BLA"}},
                                  "NAc": {"subset": {"region": "NAc"}, "exclude": ["NAc_3"]}})
    resolved = resolve_analyses(config, split_sheet())
    assert resolved["BLA"]["samples"] == [f"BLA_{i}" for i in range(8)]
    assert resolved["BLA"]["runs"] == ["SRRBLA0", "SRRBLA0b"] + [f"SRRBLA{i}" for i in range(1, 8)]
    assert resolved["NAc"]["samples"] == [f"NAc_{i}" for i in range(8) if i != 3]
    assert not {"SRRNAc3", "SRRNAc3b"} & set(resolved["NAc"]["runs"])


def test_the_subject_check_counts_samples_and_not_runs():
    config = dict(BASE, subject_column="mouse", analyses={"BLA": {"subset": {"region": "BLA"}}})
    assert list(resolve_analyses(config, split_sheet())) == ["BLA"]
    with pytest.raises(ValueError, match="2 values of 'mouse' have more than one sample"):
        resolve_analyses(dict(config, analyses={"some": {"exclude": [f"NAc_{i}" for i in range(2, 8)]}}), split_sheet())


def test_runs_of_one_sample_must_share_a_layout():
    samples = split_sheet()
    samples.loc[samples["run"] == "SRRNAc3b", "library_layout"] = "SINGLE"
    with pytest.raises(ValueError, match="sample 'NAc_3' has runs with different library_layout"):
        resolve_analyses(BASE, samples)


@pytest.mark.parametrize("change, use", [
    ({"analyses": {"a": {"design": "~ spots + group", "numeric_columns": {"spots": "continuous"}}}}, "design term"),
    ({"analyses": {"a": {"contrasts": {"x": ["spots", "101", "100"]}}}}, "contrast 'x': factor"),
    ({"analyses": {"a": {"subset": {"spots": "100"}}}}, "subset column"),
    ({"analyses": {"a": {"pca_group": "spots"}}}, "pca_group"),
    ({"subject_column": "spots"}, "subject_column"),
])
def test_a_column_that_differs_between_runs_of_a_sample_is_refused(change, use):
    with pytest.raises(ValueError) as error:
        resolve_analyses(dict(BASE, **change), split_sheet())
    assert f"{use} 'spots' has more than one value among the runs of sample 'BLA_0'" in str(error.value)


def test_a_column_with_one_value_per_sample_is_usable_beside_a_run_level_column():
    samples = split_sheet().assign(lane=lambda d: ["L2" if run.endswith("b") else "L1" for run in d["run"]])
    config = dict(BASE, analyses={"a": {"design": "~ region + group", "subset": {"region": ["BLA", "NAc"]}}})
    resolved = resolve_analyses(config, samples)["a"]
    assert len(resolved["runs"]) == 18 and len(resolved["samples"]) == 16
    with pytest.raises(ValueError, match="design term 'lane'.*sample 'BLA_0'"):
        resolve_analyses(dict(BASE, analyses={"a": {"design": "~ lane + group"}}), samples)


@pytest.mark.parametrize("design", ["~ 0 + group", "~ group + 0", "~ group - 1", "~0+group"])
def test_a_design_without_an_intercept_is_refused(design):
    config = dict(BASE, deseq2=dict(BASE["deseq2"], design=design))
    with pytest.raises(ValueError, match="no intercept"):
        resolve_analyses(config, sheet())


def test_numeric_column_declarations_are_checked():
    samples = sheet().assign(batch=[str(i % 3 + 1) for i in range(16)], cohort=["c1", "c2"] * 8)
    config = dict(BASE, deseq2=dict(BASE["deseq2"], design="~ batch + group", numeric_columns={"batch": "continuous"}))
    resolved = resolve_analyses(config, samples)
    assert resolved["main"]["continuous"] == ["batch"] and resolved["main"]["categorical"] == ["group"]
    config["deseq2"]["numeric_columns"] = {"batch": "categorical", "group": "categorical"}
    with pytest.raises(ValueError, match=r"numeric_columns names \['group'\]"):
        resolve_analyses(config, samples)
    config["deseq2"].update(design="~ cohort + batch + group", numeric_columns={"batch": "categorical", "cohort": "continuous"})
    with pytest.raises(ValueError, match=r"declares \['cohort'\] continuous"):
        resolve_analyses(config, samples)

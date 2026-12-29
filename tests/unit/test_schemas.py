"""The schemas accept every configuration and sample sheet in the repository
and stop the mistakes they exist for."""
import copy
import glob
import pathlib

import pandas as pd
import pytest
import yaml
from snakemake.utils import validate

ROOT = pathlib.Path(__file__).resolve().parents[2]
CONFIG_SCHEMA = str(ROOT / "workflow/schemas/config.schema.yaml")
SAMPLES_SCHEMA = str(ROOT / "workflow/schemas/samples.schema.yaml")
CONFIGS = ["config/config.yaml", ".test/config/config.yaml", "tests/reads/config.yaml",
           "tests/fixtures/sim_study/config.yaml", "tests/fixtures/sim_null/config.yaml"] + sorted(
    str(pathlib.Path(p).relative_to(ROOT)) for p in glob.glob(str(ROOT / "config/studies/*/config*.yaml"))
)
SHEETS = ["config/samples.tsv", ".test/config/samples.tsv", "tests/reads/data/samples.tsv",
          "tests/fixtures/sim_study/samples.tsv", "tests/fixtures/sim_null/samples.tsv"] + sorted(
    str(pathlib.Path(p).relative_to(ROOT)) for p in glob.glob(str(ROOT / "config/studies/*/samples*.tsv"))
)


def load(path="config/config.yaml"):
    return yaml.safe_load((ROOT / path).read_text())


def check(config):
    validate(config, CONFIG_SCHEMA, set_default=False)


def sheet(**changes):
    frame = pd.DataFrame({"run": ["SRR1", "SRR2"], "sample": ["a_1", "b-2"],
                          "library_layout": ["PAIRED", "SINGLE"], "note": ["x", None]}, dtype=str)
    for column, value in changes.items():
        frame.loc[0, column] = value
    return frame


@pytest.mark.parametrize("path", CONFIGS)
def test_every_configuration_in_the_repository_is_valid(path):
    check(load(path))


@pytest.mark.parametrize("path", SHEETS)
def test_every_sample_sheet_in_the_repository_is_valid(path):
    validate(pd.read_csv(ROOT / path, sep="\t", dtype=str), SAMPLES_SCHEMA, set_default=False)


def test_validation_does_not_change_the_configuration():
    config = load()
    before = copy.deepcopy(config)
    check(config)
    assert config == before


@pytest.mark.parametrize("section, key, value", [
    (None, "contrast", {"a_vs_b": ["condition", "a", "b"]}),
    ("deseq2", "contrast_detecton", 0.5),
    ("deseq2", "lfc_shrink", "apeglmm"),
    ("deseq2", "label_shuffles", -1),
    ("deseq2", "alpha", 5),
    ("deseq2", "design", "condition"),
    ("salmon", "kmer", 32),
    ("contrasts", "a_vs_b", ["condition", "a"]),
    ("reference", "genome_url", "GRCm39.fa.gz"),
    ("marker_panels", "one_gene", ["Ttr"]),
    ("enrichment", "gene_set_file", "config/gene_sets.tsv"),
    ("enrichment", "gene_sets_file", ""),
])
def test_a_wrong_setting_stops_the_run(section, key, value):
    config = load()
    target = config if section is None else config.setdefault(section, {})
    target[key] = value
    with pytest.raises(Exception, match="(?i)validat|schema|not valid|is not|does not|unexpected"):
        check(config)


def test_a_gene_sets_file_is_an_allowed_setting():
    config = load()
    config["enrichment"]["gene_sets_file"] = "config/gene_sets.tsv"
    check(config)


def test_a_missing_section_stops_the_run():
    config = load()
    del config["salmon"]
    with pytest.raises(Exception, match="salmon"):
        check(config)


@pytest.mark.parametrize("entry", [
    {"desing": "~ group"},
    {"subset": "BLA"},
    {"contrasts": {"x": ["group", "a"]}},
    {"label_shuffles": 2.5},
])
def test_a_wrong_analysis_entry_stops_the_run(entry):
    config = load()
    config["analyses"] = {"one": entry}
    with pytest.raises(Exception):
        check(config)


def test_a_valid_analysis_block_passes():
    config = load()
    config["subject_column"] = "mouse_id"
    config["marker_panels"] = {"choroid_plexus": ["Ttr", "Folr1"]}
    config["analyses"] = {
        "amygdala": {"subset": {"brain_region": "BLA"}, "exclude": ["s1"], "design": "~ choroid_plexus + group",
                     "contrasts": {"a_vs_b": ["group", "a", "b"]}, "label_shuffles": 20},
        "both": {"subset": {"brain_region": ["BLA", "NAc"]}, "contrasts": {}, "design": "~ 1",
                 "allow_repeated_subjects": True},
        "everything": None,
    }
    check(config)


@pytest.mark.parametrize("change", [
    {"type": "eqtls"},
    {"name": "has space"},
    {"qvalue": 0.05},
])
def test_a_wrong_axis_stops_the_run(change):
    config = load()
    config["annotation"]["axes"][0].update(change)
    with pytest.raises(Exception):
        check(config)


def test_a_valid_sample_sheet_passes_with_empty_cells_in_free_columns():
    validate(sheet(), SAMPLES_SCHEMA, set_default=False)


@pytest.mark.parametrize("column, value", [
    ("run", "GSM7112717"),
    ("run", "SRR12 "),
    ("sample", "BLA H24"),
    ("sample", "a/b"),
    ("library_layout", "paired"),
    ("library_layout", None),
])
def test_a_wrong_sample_row_stops_the_run(column, value):
    with pytest.raises(Exception):
        validate(sheet(**{column: value}), SAMPLES_SCHEMA, set_default=False)

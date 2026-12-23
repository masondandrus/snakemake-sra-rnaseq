import sys

import pandas as pd

from analyses import resolve_analyses
from conftest import load


def query_rows():
    return pd.DataFrame({
        "run": ["SRR1", "SRR2", "SRR3", "SRR4", "SRR5", "SRR6"],
        "sample": ["A", "A", "B", "C", "D", "E"],
        "condition": ["drug", "drug", "drug", "saline", "saline", "saline"],
        "library_layout": ["PAIRED"] * 6,
    })


def write_sheet(tmp_path, monkeypatch, rows):
    module = load("fetch_sra_metadata")
    monkeypatch.setattr(module, "run_query", lambda sql, study, project: rows)
    out = tmp_path / "samples.tsv"
    monkeypatch.setattr(sys, "argv", ["fetch_sra_metadata.py", "--study", "SRP1", "--out", str(out)])
    module.main()
    return pd.read_csv(out, sep="\t", dtype=str)


def test_runs_of_one_sample_keep_its_name(tmp_path, monkeypatch, capsys):
    sheet = write_sheet(tmp_path, monkeypatch, query_rows())
    assert sheet["sample"].tolist() == ["A", "A", "B", "C", "D", "E"]
    assert "Sample names with several runs: 1" in capsys.readouterr().out


def test_query_rows_resolve_to_one_sample_per_library(tmp_path, monkeypatch):
    sheet = write_sheet(tmp_path, monkeypatch, query_rows())
    config = {
        "deseq2": {"design": "~ condition", "min_count": 10, "min_samples": 2},
        "contrasts": {"drug_vs_saline": ["condition", "drug", "saline"]},
    }
    resolved = resolve_analyses(config, sheet)["main"]
    assert resolved["samples"] == ["A", "B", "C", "D", "E"]
    assert len(resolved["runs"]) == 6

import pandas as pd
import pytest


@pytest.fixture
def marker_scores():
    from conftest import load
    return load("marker_scores")


def table():
    tpm = pd.DataFrame(
        {"s1": [0.0, 1.0, 50.0, 7.0], "s2": [3.0, 3.0, 50.0, 7.0], "s3": [15.0, 31.0, 50.0, 9.0]},
        index=["g1", "g2", "g3", "g4"])
    symbols = {"g1": "Ttr", "g2": "Folr1", "g3": "Actb", "g4": "Kl"}
    return tpm, symbols


def test_score_is_the_mean_standardized_log_expression(marker_scores):
    tpm, symbols = table()
    scores, used = marker_scores.score(tpm, symbols, {"choroid": ["Ttr", "Folr1", "Missing"]})
    assert used["choroid"] == ["Folr1", "Ttr"]
    assert list(scores.index) == ["s1", "s2", "s3"]
    assert scores["choroid"].is_monotonic_increasing
    assert scores["choroid"].mean() == pytest.approx(0)


def test_a_panel_needs_two_genes_that_vary(marker_scores):
    tpm, symbols = table()
    with pytest.raises(ValueError, match="needs at least 2"):
        marker_scores.score(tpm, symbols, {"flat": ["Actb", "Ttr"]})


def test_no_panels_gives_a_table_with_samples_only(marker_scores, tmp_path):
    tpm, symbols = table()
    tpm.to_csv(tmp_path / "tpm.tsv", sep="\t")
    pd.DataFrame({"tx_id": ["t1"], "gene_id": ["g1"], "gene_symbol": ["Ttr"]}).to_csv(tmp_path / "t2g.tsv", sep="\t", index=False)
    marker_scores.main(["--tpm", str(tmp_path / "tpm.tsv"), "--tx2gene", str(tmp_path / "t2g.tsv"),
                        "--panels", "{}", "--out", str(tmp_path / "out.tsv")])
    assert list(pd.read_csv(tmp_path / "out.tsv", sep="\t").columns) == ["sample"]

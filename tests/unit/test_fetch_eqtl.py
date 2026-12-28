import json

import pytest

RATGTEX = (
    b"tissue\tgene_id\tqval\tvariant_id\n"
    b"NAcc\tENSRNOG00000000001.5\t0.01\tchr1:100\n"
    b"NAcc\tENSRNOG00000000001.5\t0.001\tchr1:200\n"
    b"NAcc\tENSRNOG00000000002\t0.20\tchr1:300\n"
    b"PL\tENSRNOG00000000003\t0.01\tchr2:100\n"
)
GTEX_BULK = (
    b"gene_id\tqval\tvariant_id\n"
    b"ENSG00000000001.12\t0.001\tchr1_1_A_G_b38\n"
    b"ENSG00000000002.3\t0.30\tchr1_2_A_G_b38\n"
)


def test_ratgtex_source_returns_genes_for_one_tissue(fetch_eqtl, monkeypatch):
    monkeypatch.setattr(fetch_eqtl, "http_get", lambda url: RATGTEX)
    table, src = fetch_eqtl.from_ratgtex("NAcc", 0.05, None)
    assert list(table["gene_id"]) == ["ENSRNOG00000000001"]
    assert table["eqtl_qval"].iloc[0] == 0.001
    assert table["eqtl_variant"].iloc[0] == "chr1:200"


def test_gtex_bulk_file_source_runs(fetch_eqtl, monkeypatch):
    monkeypatch.setattr(fetch_eqtl, "http_get", lambda url: GTEX_BULK)
    table, src = fetch_eqtl.from_gtex("x", 0.05, "https://example.org/egenes.txt")
    assert list(table["gene_id"]) == ["ENSG00000000001"]


def test_species_is_fixed_by_gtex_and_ratgtex(fetch_eqtl):
    assert fetch_eqtl.resolve_species("ratgtex", None) == "Rattus norvegicus"
    assert fetch_eqtl.resolve_species("gtex", "Homo sapiens") == "Homo sapiens"


def test_a_wrong_declared_species_stops_the_script(fetch_eqtl):
    with pytest.raises(SystemExit) as err:
        fetch_eqtl.resolve_species("ratgtex", "Homo sapiens")
    assert "Rattus norvegicus" in str(err.value)


def test_file_source_needs_and_uses_the_declared_species(fetch_eqtl, tmp_path):
    with pytest.raises(SystemExit):
        fetch_eqtl.resolve_species("file", None)
    assert fetch_eqtl.resolve_species("file", "Mus musculus") == "Mus musculus"


def test_main_writes_axis_and_provenance_for_a_file_source(fetch_eqtl, tmp_path, monkeypatch):
    src = tmp_path / "eqtl.tsv"
    src.write_text("gene_id\teqtl_qval\nENSMUSG00000000001\t0.01\nENSMUSG00000000002\t0.5\n")
    out, prov = tmp_path / "axis.tsv", tmp_path / "axis.json"
    monkeypatch.setattr("sys.argv", [
        "fetch_eqtl.py", "--axis", "eQTL_mouse", "--source", "file", "--region", "NAc",
        "--url", str(src), "--species", "Mus musculus",
        "--out", str(out), "--provenance", str(prov),
    ])
    fetch_eqtl.main()
    record = json.loads(prov.read_text())
    assert record["species"] == "Mus musculus"
    assert record["n_genes"] == 1
    assert out.read_text().splitlines()[0].split("\t") == [
        "gene_id", "eQTL_mouse_qval", "eQTL_mouse_variant"]


def test_the_release_of_each_source_is_recorded(fetch_eqtl):
    release = fetch_eqtl.resource_release
    assert release("ratgtex", None) == "v3_rn7"
    assert release("ratgtex", "https://example.org/eqtls_indep.v4_rn8.txt") == "v4_rn8"
    assert release("ratgtex", "https://example.org/table.txt") == "not named in the address"
    assert release("gtex", None, ["gtex_v8", "gtex_v8"]) == "gtex_v8"
    assert release("gtex", None, []) == "not reported by the service"
    assert release("gtex", "https://example.org/egenes.txt") == "table supplied by the user"
    assert release("file", "/data/eqtl.tsv") == "table supplied by the user"


def test_the_gtex_service_release_is_read_from_its_records(fetch_eqtl, monkeypatch):
    class Reply:
        status_code = 200

        def json(self):
            return {"data": [{"gencodeId": "ENSG00000000001.4", "qValue": 0.001, "variantId": "v1",
                              "datasetId": "gtex_v8"},
                             {"gencodeId": "ENSG00000000002.1", "qValue": 0.5, "variantId": "v2",
                              "datasetId": "gtex_v8"}],
                    "paging_info": {"numberOfPages": 1}}

    import requests
    monkeypatch.setattr(requests, "get", lambda *a, **k: Reply())
    table, src = fetch_eqtl.from_gtex_api("Brain_Nucleus_accumbens_basal_ganglia", 0.05)
    assert list(table["gene_id"]) == ["ENSG00000000001"]
    assert table.attrs["reported_release"] == ["gtex_v8"]
    assert fetch_eqtl.resource_release("gtex", None, table.attrs["reported_release"]) == "gtex_v8"


RATGTEX_P_ONLY = (
    b"tissue\tgene_id\tpval_beta\tvariant_id\n"
    b"NAcc\tENSRNOG00000000001.5\t0.01\tchr1:100\n"
    b"NAcc\tENSRNOG00000000001.5\t0.000001\tchr1:200\n"
    b"NAcc\tENSRNOG00000000002\t0.04\tchr1:300\n"
)


def test_a_table_with_p_values_only_stops_the_default_run(fetch_eqtl, monkeypatch):
    monkeypatch.setattr(fetch_eqtl, "http_get", lambda url: RATGTEX_P_ONLY)
    with pytest.raises(SystemExit) as err:
        fetch_eqtl.from_ratgtex("NAcc", 0.05, None)
    assert "no q-value column" in str(err.value) and "pval_beta" in str(err.value)
    with pytest.raises(SystemExit) as err:
        fetch_eqtl.from_ratgtex("NAcc", 0.05, None, statistic="qvalue")
    assert "no q-value column" in str(err.value)


def test_a_p_value_filter_needs_its_own_threshold_and_keeps_its_name(fetch_eqtl, monkeypatch):
    monkeypatch.setattr(fetch_eqtl, "http_get", lambda url: RATGTEX_P_ONLY)
    with pytest.raises(SystemExit) as err:
        fetch_eqtl.from_ratgtex("NAcc", 0.05, None, statistic="pvalue")
    assert "pvalue threshold" in str(err.value)
    table, _ = fetch_eqtl.from_ratgtex("NAcc", 0.05, None, statistic="pvalue", pvalue=1e-5)
    assert list(table.columns) == ["gene_id", "eqtl_pval", "eqtl_variant"]
    assert list(table["gene_id"]) == ["ENSRNOG00000000001"]
    assert table["eqtl_variant"].iloc[0] == "chr1:200"
    assert table.attrs["record"] == {"statistic": "pvalue", "statistic_column": "pval_beta", "threshold": 1e-5}


def test_no_filter_keeps_every_listed_gene_and_says_so(fetch_eqtl, monkeypatch):
    monkeypatch.setattr(fetch_eqtl, "http_get", lambda url: RATGTEX_P_ONLY)
    table, _ = fetch_eqtl.from_ratgtex("NAcc", 0.05, None, statistic="none")
    assert sorted(table["gene_id"]) == ["ENSRNOG00000000001", "ENSRNOG00000000002"]
    assert "eqtl_qval" not in table.columns and "eqtl_pval" in table.columns
    assert table.attrs["record"]["statistic"] == "none"
    assert table.attrs["record"]["threshold"] is None


def test_the_gtex_service_is_not_filtered_on_a_nominal_p_value(fetch_eqtl, monkeypatch):
    class Reply:
        status_code = 200

        def json(self):
            return {"data": [{"gencodeId": "ENSG00000000001.4", "pValue": 1e-9, "variantId": "v1"}],
                    "paging_info": {"numberOfPages": 1}}

    import requests
    monkeypatch.setattr(requests, "get", lambda *a, **k: Reply())
    with pytest.raises(SystemExit) as err:
        fetch_eqtl.from_gtex_api("Brain_Nucleus_accumbens_basal_ganglia", 0.05)
    assert "pValue" in str(err.value)


def test_a_file_without_a_statistic_is_a_gene_list(fetch_eqtl, tmp_path, monkeypatch):
    src = tmp_path / "eqtl.tsv"
    src.write_text("gene_id\n007\nENSMUSG00000000002\nENSMUSG00000000002\n")
    out, prov = tmp_path / "axis.tsv", tmp_path / "axis.json"
    monkeypatch.setattr("sys.argv", [
        "fetch_eqtl.py", "--axis", "eQTL_mouse", "--source", "file", "--region", "NAc",
        "--url", str(src), "--species", "Mus musculus",
        "--out", str(out), "--provenance", str(prov),
    ])
    fetch_eqtl.main()
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == ["gene_id", "eQTL_mouse_variant"]
    assert [line.split("\t")[0] for line in lines[1:]] == ["007", "ENSMUSG00000000002"]
    record = json.loads(prov.read_text())
    assert record["statistic"] == "none" and record["threshold"] is None and record["n_genes"] == 2


def test_the_provenance_names_the_statistic_and_its_column(fetch_eqtl, tmp_path, monkeypatch):
    src = tmp_path / "eqtl.tsv"
    src.write_text("gene_id\teqtl_pval\nENSMUSG00000000001\t1e-8\nENSMUSG00000000002\t0.01\n")
    out, prov = tmp_path / "axis.tsv", tmp_path / "axis.json"
    monkeypatch.setattr("sys.argv", [
        "fetch_eqtl.py", "--axis", "eQTL_mouse", "--source", "file", "--region", "NAc",
        "--url", str(src), "--species", "Mus musculus", "--statistic", "pvalue", "--pvalue", "1e-5",
        "--out", str(out), "--provenance", str(prov),
    ])
    fetch_eqtl.main()
    record = json.loads(prov.read_text())
    assert (record["statistic"], record["statistic_column"], record["threshold"]) == ("pvalue", "eqtl_pval", 1e-5)
    assert out.read_text().splitlines()[0].split("\t") == ["gene_id", "eQTL_mouse_pval", "eQTL_mouse_variant"]
    assert record["n_genes"] == 1

import gzip
import json

import pandas as pd
import pytest


def write_library(root, run, paired=True, decoys=100):
    report = {"summary": {"before_filtering": {"total_reads": 2000, "q30_rate": 0.9},
                          "after_filtering": {"total_reads": 1800}},
              "duplication": {"rate": 0.3}, "adapter_cutting": {"adapter_trimmed_reads": 500}}
    if paired:
        report["read2_before_filtering"] = {}
        report["insert_size"] = {"peak": 124}
    (root / "fastp").mkdir(exist_ok=True)
    (root / "fastp" / f"{run}.fastp.json").write_text(json.dumps(report))
    folder = root / "salmon" / run / "aux_info"
    folder.mkdir(parents=True)
    (folder / "meta_info.json").write_text(json.dumps(
        {"num_processed": 900, "num_mapped": 450, "num_decoy_fragments": decoys,
         "num_fragments_filtered_vm": 90}))
    (folder.parent / "lib_format_counts.json").write_text(json.dumps({"expected_format": "ISR"}))
    pd.DataFrame({"Name": ["ENSMUST1.1", "ENSMUST2.3", "ENSMUST3.1", "ENSMUST4.1"],
                  "NumReads": [50.0, 30.0, 15.0, 5.0]}).to_csv(folder.parent / "quant.sf", sep="\t", index=False)


@pytest.fixture
def study(tmp_path):
    write_library(tmp_path, "SRR1")
    write_library(tmp_path, "SRR2", paired=False, decoys=300)
    with gzip.open(tmp_path / "tx.fa.gz", "wt") as fh:
        fh.write(">ENSMUST1.1|ENSMUSG1.1|-|-|Actb-201|Actb|1000|protein_coding|\nACGT\n"
                 ">ENSMUST2.3|ENSMUSG2.1|-|-|mt-Rnr2-201|mt-Rnr2|1000|Mt_rRNA|\nACGT\n"
                 ">ENSMUST3.1|ENSMUSG3.1|-|-|mt-Co1-201|mt-Co1|1000|protein_coding|\nACGT\n"
                 ">ENSMUST4.1|ENSMUSG4.1|-|-|Rn18s-201|Rn18s|1000|rRNA|\nACGT\n")
    samples = pd.DataFrame({"run": ["SRR1", "SRR2", "SRR3"], "sample": ["a", "b", "c"]})
    return tmp_path, samples


def test_metrics_per_library(study, library_metrics):
    root, samples = study
    biotypes = library_metrics.read_biotypes(root / "tx.fa.gz")
    table = library_metrics.build(samples, root / "fastp", root / "salmon", biotypes).set_index("run")
    a = table.loc["SRR1"]
    assert a["read_pairs"] == 1000 and a["kept_fraction"] == 0.9 and a["insert_size_peak"] == 124
    assert a["mapping_rate"] == 0.5 and a["decoy_fraction"] == pytest.approx(100 / 900)
    assert a["rrna_fraction"] == pytest.approx(0.35) and a["mito_fraction"] == pytest.approx(0.45)
    assert a["top_gene"] == "Actb" and a["top_gene_fraction"] == pytest.approx(0.5)
    assert a["library_type"] == "ISR"


def test_single_end_library_and_missing_library(study, library_metrics):
    root, samples = study
    table = library_metrics.build(samples, root / "fastp", root / "salmon", {}).set_index("run")
    assert table.loc["SRR2", "read_pairs"] == 2000
    assert pd.isna(table.loc["SRR2", "insert_size_peak"])
    assert table.loc["SRR2", "decoy_fraction"] == pytest.approx(300 / 900)
    assert pd.isna(table.loc["SRR3", "mapping_rate"])
    assert "rrna_fraction" not in table.columns


def test_command_line_writes_the_table(study, library_metrics, tmp_path):
    root, samples = study
    samples.to_csv(root / "samples.tsv", sep="\t", index=False)
    out = tmp_path / "metrics.tsv"
    library_metrics.main(["--samples", str(root / "samples.tsv"), "--fastp-dir", str(root / "fastp"),
                          "--salmon-dir", str(root / "salmon"), "--transcriptome", str(root / "tx.fa.gz"),
                          "--out", str(out)])
    assert len(pd.read_csv(out, sep="\t")) == 3

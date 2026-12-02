import gzip

import pandas as pd
import pytest

from conftest import load

MATRIX = "\n".join([
    '!Series_title\t"A study"',
    '!Sample_title\t"1_BLA_A"\t"2_BLA_B"\t"1_NAc_A"\t"2_PFC_B"',
    '!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"',
    '!Sample_characteristics_ch1\t"brain region: BLA"\t"brain region: BLA"\t"brain region: NAc"\t"brain region: PFC"',
    '!Sample_characteristics_ch1\t"mouse id: 1"\t"mouse id: 2"\t"mouse id: 1"\t"mouse id: 2"',
    '!Sample_characteristics_ch1\t"group: A"\t"group: B"\t"group: A"\t"group: B"',
    '!Sample_relation\t"BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN1"\t"BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN2"\t"BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN3"\t"BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN4"',
    '!Sample_relation\t"SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX1"\t"SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX2"\t"SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX3"\t"SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX4"',
]) + "\n"
RUNINFO = (
    "Run,spots,Experiment,LibraryLayout,SampleName\n"
    "SRR1,100,SRX1,PAIRED,GSM1\nSRR2,200,SRX2,PAIRED,GSM2\n"
    "SRR3,300,SRX3,PAIRED,GSM3\nSRR3b,50,SRX3,PAIRED,GSM3\nSRR4,400,SRX4,SINGLE,GSM4\n"
)


@pytest.fixture
def files(tmp_path):
    matrix = tmp_path / "GSE1_series_matrix.txt.gz"
    with gzip.open(matrix, "wt") as fh:
        fh.write(MATRIX)
    runinfo = tmp_path / "runinfo.csv"
    runinfo.write_text(RUNINFO)
    return tmp_path, matrix, runinfo


def run(files, *extra):
    tmp, matrix, runinfo = files
    out = tmp / "samples.tsv"
    load("geo_sample_sheet").main(["--matrix", str(matrix), "--runinfo", str(runinfo),
                                   "--out", str(out), *extra])
    return pd.read_csv(out, sep="\t", dtype=str)


def test_characteristics_become_columns_and_runs_become_rows(files):
    sheet = run(files, "--sample", "{brain_region}_{group}_m{mouse_id}")
    assert list(sheet.columns[:3]) == ["run", "sample", "library_layout"]
    assert {"brain_region", "mouse_id", "group", "gsm", "srx", "biosample", "spots"} <= set(sheet.columns)
    assert len(sheet) == 5
    row = sheet.set_index("run").loc["SRR2"]
    assert (row["sample"], row["brain_region"], row["group"], row["mouse_id"]) == ("BLA_B_m2", "BLA", "B", "2")


def test_keep_filters_samples(files):
    sheet = run(files, "--keep", "brain region=BLA,NAc")
    assert set(sheet["brain_region"]) == {"BLA", "NAc"}
    assert "SRR4" not in set(sheet["run"])


def test_two_runs_of_one_sample_share_a_sample_name(files):
    sheet = run(files, "--sample", "{brain_region}_m{mouse_id}")
    assert list(sheet[sheet["gsm"] == "GSM3"]["sample"]) == ["NAc_m1", "NAc_m1"]


def test_a_sample_without_a_run_stops_the_script(files):
    tmp, matrix, runinfo = files
    runinfo.write_text(RUNINFO.replace("SRR2,200,SRX2,PAIRED,GSM2\n", ""))
    with pytest.raises(SystemExit) as err:
        run(files)
    assert "no run" in str(err.value)


def test_an_unknown_column_and_an_existing_output_stop_the_script(files):
    with pytest.raises(SystemExit) as err:
        run(files, "--sample", "{region}")
    assert "region" in str(err.value)
    run(files)
    with pytest.raises(SystemExit) as err:
        run(files)
    assert "exists" in str(err.value)

"""A wrong configuration or sample sheet stops the workflow before any job."""
import pathlib
import shutil
import subprocess
import sys

import pytest
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[2]


def dry_run(workdir):
    return subprocess.run(
        [sys.executable, "-m", "snakemake", "-n", "-s", str(ROOT / "workflow/Snakefile"),
         "--directory", str(workdir), "--cores", "1"],
        capture_output=True, text=True,
    )


@pytest.fixture()
def workdir(tmp_path):
    shutil.copytree(ROOT / ".test/config", tmp_path / "config")
    return tmp_path


def edit_config(workdir, change):
    path = workdir / "config/config.yaml"
    config = yaml.safe_load(path.read_text())
    change(config)
    path.write_text(yaml.safe_dump(config, sort_keys=False))


def test_the_unchanged_copy_plans_jobs(workdir):
    done = dry_run(workdir)
    assert done.returncode == 0, done.stderr[-2000:]


def test_a_misspelled_setting_is_named(workdir):
    edit_config(workdir, lambda c: c["deseq2"].update(contrast_detecton=0.5))
    done = dry_run(workdir)
    assert done.returncode != 0
    assert "contrast_detecton" in done.stdout + done.stderr


def test_an_unknown_section_is_named(workdir):
    edit_config(workdir, lambda c: c.update(contrast={"a": ["condition", "x", "y"]}))
    done = dry_run(workdir)
    assert done.returncode != 0
    assert "contrast" in done.stdout + done.stderr


def test_a_sample_sheet_without_a_required_column_is_named(workdir):
    sheet = workdir / "config/samples.tsv"
    lines = [line.split("\t") for line in sheet.read_text().splitlines()]
    column = lines[0].index("library_layout")
    sheet.write_text("\n".join("\t".join(v for i, v in enumerate(line) if i != column) for line in lines) + "\n")
    done = dry_run(workdir)
    assert done.returncode != 0
    assert "library_layout" in done.stdout + done.stderr


def test_a_repeated_run_is_named(workdir):
    sheet = workdir / "config/samples.tsv"
    lines = sheet.read_text().splitlines()
    sheet.write_text("\n".join(lines + [lines[1]]) + "\n")
    done = dry_run(workdir)
    assert done.returncode != 0
    assert "more than once" in done.stdout + done.stderr


def test_a_run_level_column_in_the_design_is_named_with_its_sample(workdir):
    edit_config(workdir, lambda c: c["deseq2"].update(design="~ spots + condition"))
    done = dry_run(workdir)
    assert done.returncode != 0
    assert ("design term 'spots' has more than one value among the runs of sample 'trt_3'"
            in done.stdout + done.stderr)


def test_two_layouts_in_one_sample_are_named(workdir):
    sheet = workdir / "config/samples.tsv"
    sheet.write_text(sheet.read_text().replace("SRR1000007\ttrt_3\ttreated\tSINGLE", "SRR1000007\ttrt_3\ttreated\tPAIRED"))
    done = dry_run(workdir)
    assert done.returncode != 0
    assert "sample 'trt_3' has runs with different library_layout values" in done.stdout + done.stderr


def test_a_sample_with_two_runs_is_imported_once(workdir):
    done = dry_run(workdir)
    assert done.returncode == 0, done.stderr[-2000:]
    plan = done.stdout
    assert plan.count("results/salmon/SRR1000006/quant.sf") and plan.count("results/salmon/SRR1000007/quant.sf")
    jobs = {line.split()[0]: int(line.split()[1]) for line in plan.splitlines()
            if len(line.split()) == 2 and line.split()[1].isdigit()}
    assert jobs["tximport"] == 1 and jobs["salmon_quant_se"] == 4 and jobs["salmon_quant_pe"] == 3


def test_a_wrong_layout_is_named(workdir):
    sheet = workdir / "config/samples.tsv"
    sheet.write_text(sheet.read_text().replace("PAIRED", "paired", 1))
    done = dry_run(workdir)
    assert done.returncode != 0
    assert "paired" in done.stdout + done.stderr

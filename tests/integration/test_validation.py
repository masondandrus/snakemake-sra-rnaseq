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


def test_a_wrong_layout_is_named(workdir):
    sheet = workdir / "config/samples.tsv"
    sheet.write_text(sheet.read_text().replace("PAIRED", "paired", 1))
    done = dry_run(workdir)
    assert done.returncode != 0
    assert "paired" in done.stdout + done.stderr

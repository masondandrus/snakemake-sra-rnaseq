import importlib.util
import pathlib
import sys

import pytest

SCRIPTS = pathlib.Path(__file__).resolve().parents[2] / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS.parent / "lib"))


def load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def fetch_eqtl():
    return load("fetch_eqtl")


@pytest.fixture
def fetch_gwas():
    return load("fetch_gwas")


@pytest.fixture
def curate():
    return load("curate_samples")


@pytest.fixture
def library_metrics():
    return load("library_metrics")

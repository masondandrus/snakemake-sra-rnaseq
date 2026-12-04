"""Every environment file has a pin file for linux-64 that agrees with it."""
import pathlib
import re

import pytest
import yaml

ENVS = pathlib.Path(__file__).resolve().parents[2] / "workflow/envs"
SPECS = sorted(ENVS.glob("*.yaml"))


def pinned(path):
    """Package name -> version, from the explicit URLs of a pin file."""
    packages = {}
    for line in path.read_text().splitlines():
        if not line.startswith("http"):
            continue
        url, _, checksum = line.partition("#")
        assert re.fullmatch(r"[0-9a-f]{32}", checksum), f"{path.name}: no checksum on {url}"
        assert re.search(r"/(linux-64|noarch)/", url), f"{path.name}: other platform in {url}"
        name, version, _build = re.sub(r"\.(conda|tar\.bz2)$", "", url.rsplit("/", 1)[1]).rsplit("-", 2)
        packages[name] = version
    return packages


@pytest.mark.parametrize("spec", SPECS, ids=lambda p: p.stem)
def test_the_pin_file_holds_what_the_environment_file_asks_for(spec):
    pin = ENVS / f"{spec.stem}.linux-64.pin.txt"
    assert pin.exists(), f"no pin file for {spec.name}"
    lines = [line for line in pin.read_text().splitlines() if not line.startswith("#")]
    assert lines[0] == "@EXPLICIT"
    packages = pinned(pin)
    for dependency in yaml.safe_load(spec.read_text())["dependencies"]:
        name, constraint = re.fullmatch(r"(\S+?)\s*([=<>!].*)?", dependency.strip()).groups()
        assert name in packages, f"{spec.name} asks for {name}; the pin file lacks it"
        exact = re.fullmatch(r"==?\s*([^,<>=]+)", constraint or "")
        if exact:
            wanted, got = exact.group(1).strip(), packages[name]
            assert got == wanted or got.startswith((wanted + ".", wanted + "_")), (
                f"{spec.name} asks for {name} {wanted}; the pin file holds {got}")


def test_no_pin_file_without_an_environment_file():
    for pin in ENVS.glob("*.pin.txt"):
        assert (ENVS / f"{pin.name.split('.')[0]}.yaml").exists(), pin.name

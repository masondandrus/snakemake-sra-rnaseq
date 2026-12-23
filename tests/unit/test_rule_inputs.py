"""A rule names every file whose change must rerun it.

Snakemake follows the script that a rule names. It does not follow a helper
that the script sources, and a script path passed as a parameter points into
a temporary folder whose name changes at every invocation.
"""

import pathlib
import re

REPO = pathlib.Path(__file__).resolve().parents[2]
RULES = REPO / "workflow" / "rules"
SCRIPTS = REPO / "workflow" / "scripts"


def rule_blocks():
    blocks = {}
    for path in sorted(RULES.glob("*.smk")):
        for block in re.split(r"(?m)^(?=rule \w+:)", path.read_text()):
            found = re.match(r"rule (\w+):", block)
            if found:
                blocks[found.group(1)] = block
    return blocks


def sourced_helpers(script):
    text = (SCRIPTS / script).read_text()
    return set(re.findall(r'source\(file\.path\(snakemake@scriptdir, "lib", "([^"]+)"\)\)', text))


def test_every_sourced_helper_is_an_input_of_the_rule():
    checked = 0
    for name, block in rule_blocks().items():
        found = re.search(r'script:\s*"\.\./scripts/([^"]+)"', block)
        if not found:
            continue
        needed = sourced_helpers(found.group(1))
        declared = set()
        for call in re.findall(r"script_lib\(([^)]*)\)", block):
            declared |= set(re.findall(r'"([^"]+)"', call))
        assert declared == needed, f"rule {name}: declared {sorted(declared)}, sourced {sorted(needed)}"
        checked += bool(needed)
    assert checked >= 8


def test_helpers_load_no_further_helpers():
    for path in (SCRIPTS / "lib").glob("*.R"):
        assert "source(" not in path.read_text(), path.name


def test_no_script_path_is_passed_as_a_parameter():
    for name, block in rule_blocks().items():
        params = re.search(r"(?ms)^    params:\n(.*?)(?=^    \w+:)", block)
        assert not (params and "source_path" in params.group(1)), f"rule {name}"
        assert "{params.script" not in block, f"rule {name}"

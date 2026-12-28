"""Sample-sheet parsing, wildcard constraints, and input helper functions."""

import json
import os
import re
import shlex
import sys

import pandas as pd
from snakemake.utils import validate

sys.path.insert(0, os.path.join(workflow.basedir, "lib"))
from analyses import resolve_analyses

validate(config, "../schemas/config.schema.yaml", set_default=False)


# ---------------------------------------------------------------------------
# Sample sheet
#
# samples.tsv is one row per SRA run. workflow/scripts/geo_sample_sheet.py
# builds it from a GEO series matrix and an SRA run table. Several runs may
# name one sample; tximport.R merges them.
# ---------------------------------------------------------------------------
samples = pd.read_csv(config["samples"], sep="\t", dtype=str)
_missing = [c for c in ("run", "sample", "library_layout") if c not in samples.columns]
if _missing:
    raise ValueError(f"{config['samples']} lacks the column(s): {', '.join(_missing)}")
validate(samples, "../schemas/samples.schema.yaml", set_default=False)
_repeated = sorted(samples.loc[samples["run"].duplicated(), "run"])
if _repeated:
    raise ValueError(f"{config['samples']} lists these runs more than once: {_repeated}")
samples = samples.set_index("run", drop=False)
samples.index.names = ["run_id"]

RUNS = samples["run"].tolist()
PE_RUNS = samples.loc[samples["library_layout"] == "PAIRED", "run"].tolist()
SE_RUNS = samples.loc[samples["library_layout"] == "SINGLE", "run"].tolist()

_unknown = set(RUNS) - set(PE_RUNS) - set(SE_RUNS)
if _unknown:
    raise ValueError(
        f"library_layout must be PAIRED or SINGLE; offending runs: {sorted(_unknown)}"
    )


def constrain(runs):
    """Regex matching exactly these runs (and nothing at all if the list is empty).

    Paired- and single-end rules write some identically-named outputs (the fastp
    JSON/HTML), so pattern uniqueness alone does not disambiguate them. Scoping
    each rule's `run` wildcard to the runs of that layout resolves the DAG
    statically, without a ruleorder that would silently prefer one branch.
    """
    return "|".join(runs) if runs else "^$"


# ---------------------------------------------------------------------------
# Analyses
#
# Each analysis is a subset of the sample sheet with its own design and
# contrasts; its outputs go under results/<analysis>/. Without an `analyses`
# block there is one analysis, "main". See workflow/lib/analyses.py.
# ---------------------------------------------------------------------------
ANALYSES = resolve_analyses(config, samples)
ANALYSIS_CONTRASTS = [(a, c) for a, spec in ANALYSES.items() for c in spec["contrasts"]]


def analysis_value(key):
    return lambda w: ANALYSES[w.analysis][key]


def contrast_of(w):
    contrasts = ANALYSES[w.analysis]["contrasts"]
    if w.contrast not in contrasts:
        raise ValueError(f"analysis '{w.analysis}' has no contrast '{w.contrast}'")
    return contrasts[w.contrast]


def per_contrast(pattern, analyses=None):
    """Expand a pattern over every (analysis, contrast) pair that exists."""
    return [
        pattern.format(analysis=a, contrast=c)
        for a, c in ANALYSIS_CONTRASTS
        if analyses is None or a in analyses
    ]


def _alternatives(names):
    return "|".join(re.escape(n) for n in names) if names else "^$"


wildcard_constraints:
    run=constrain(RUNS),
    read="1|2",
    analysis=_alternatives(list(ANALYSES)),
    contrast=_alternatives(sorted({c for _, c in ANALYSIS_CONTRASTS})),


# ---------------------------------------------------------------------------
# Input helpers
# ---------------------------------------------------------------------------
def is_paired(run):
    return samples.loc[run, "library_layout"] == "PAIRED"


def trimmed_fastq(wildcards):
    """Trimmed reads for a run, layout-aware."""
    if is_paired(wildcards.run):
        return expand(
            "results/trimmed/{run}_{read}.fastq.gz", run=wildcards.run, read=["1", "2"]
        )
    return ["results/trimmed/{run}.fastq.gz".format(run=wildcards.run)]


def all_fastqc_zips():
    pe = expand("results/qc/fastqc/{run}_{read}_fastqc.zip", run=PE_RUNS, read=["1", "2"])
    se = expand("results/qc/fastqc/{run}_fastqc.zip", run=SE_RUNS)
    return pe + se


def all_fastp_reports():
    return expand("results/qc/fastp/{run}.fastp.json", run=RUNS)


# ---------------------------------------------------------------------------
# Evidence axes for the convergence module (see rules/annotate.smk)
# ---------------------------------------------------------------------------
ANNOT = config.get("annotation") or {}
ENRICH = config.get("enrichment") or {}
if "species" not in ENRICH:
    raise ValueError(
        "enrichment.species is required in the configuration, "
        'for example "Mus musculus" or "Homo sapiens"'
    )
AXES = ANNOT.get("axes", []) if ANNOT.get("enabled") else []
WGCNA_OPTS = ANNOT.get("wgcna") or {}
AXIS_BY_NAME = {a["name"]: a for a in AXES}
INTERNAL_TYPES = {"deseq2", "wgcna"}


def axes_of_type(*types):
    return [a["name"] for a in AXES if a["type"] in types]


def axis_constraint(names):
    return "|".join(names) if names else "^$"


def is_internal(name):
    return AXIS_BY_NAME[name]["type"] in INTERNAL_TYPES


SPECIES_CODE = {
    "Homo sapiens": "hsapiens",
    "Mus musculus": "mmusculus",
    "Rattus norvegicus": "rnorvegicus",
}
EQTL_SOURCE_SPECIES = {"gtex": "Homo sapiens", "ratgtex": "Rattus norvegicus"}


def axis_species(axis):
    """Species of an axis's identifiers, as the axis scripts resolve it."""
    if axis["type"] == "gwas":
        return "Homo sapiens"
    if axis["type"] == "eqtl":
        return EQTL_SOURCE_SPECIES.get(axis.get("source", "gtex")) or axis.get("species")
    return axis.get("species") or ANNOT.get("species")


def ortholog_targets():
    """Species other than the expression species that some axis needs."""
    if not ANNOT.get("orthologs", True):
        return []
    targets = sorted(
        {axis_species(a) for a in AXES} - {ANNOT.get("species"), None}
    )
    unknown = [s for s in targets + [ANNOT.get("species")] if targets and s not in SPECIES_CODE]
    if unknown:
        raise ValueError(
            f"No ortholog mapping is defined for: {unknown}. "
            f"Supported species: {sorted(SPECIES_CODE)}"
        )
    return targets


def ortholog_path(species, suffix="tsv"):
    src, dst = SPECIES_CODE[ANNOT["species"]], SPECIES_CODE[species]
    return f"resources/annotation/orthologs.{src}_to_{dst}.{suffix}"


def reference_axis():
    """Axis the overlap tests compare against."""
    if ANNOT.get("overlap_reference"):
        return ANNOT["overlap_reference"]
    deseq2_axes = axes_of_type("deseq2")
    return deseq2_axes[0] if deseq2_axes else None


def script_lib(*names):
    """Helper files that a script sources. A rule declares them as inputs, so
    that a change to a helper reruns the rule. Snakemake follows the script
    that a rule names and nothing that the script loads."""
    return [workflow.source_path(f"../scripts/lib/{name}") for name in names]


for _axis in AXES:
    if _axis["type"] == "eqtl" and _axis.get("statistic") == "pvalue" and "pvalue" not in _axis:
        raise ValueError(
            f"The eqtl axis '{_axis['name']}' sets statistic: pvalue, so it needs a pvalue threshold."
        )


def local_eqtl_table(wildcards):
    """The table of an eqtl axis with source: file, declared as an input so
    that a new table reruns the axis."""
    axis = AXIS_BY_NAME[wildcards.axis]
    return [axis["url"]] if axis.get("source") == "file" and axis.get("url") else []


def cli_opt(flag, value):
    """'--flag value' for a set value, an empty string otherwise."""
    return f"{flag} {shlex.quote(str(value))}" if value else ""


def axis_path(name, analysis, contrast, suffix="tsv"):
    """Contrast-specific axes live under results/<analysis>/; external
    resources are cached once under resources/ and reused."""
    if is_internal(name):
        return f"results/{analysis}/convergence/{contrast}.axis.{name}.{suffix}"
    return f"resources/annotation/axis.{name}.{suffix}"


def axis_inputs(w):
    return [axis_path(a["name"], w.analysis, w.contrast) for a in AXES]


def axis_provenance(w):
    return [axis_path(a["name"], w.analysis, w.contrast, "provenance.json") for a in AXES]




def analysis_targets():
    """Final outputs of every analysis."""
    targets = expand(
        "results/{analysis}/{file}",
        analysis=ANALYSES,
        file=["counts/gene_counts.tsv", "deseq2/dds.rds", "deseq2/pc_associations.tsv"],
    )
    targets += per_contrast("results/{analysis}/deseq2/{contrast}.results.tsv")
    targets += per_contrast("results/{analysis}/report/{contrast}.report.html")
    targets += [
        f"results/{name}/deseq2/label_shuffle_summary.tsv"
        for name, analysis in ANALYSES.items() if analysis["label_shuffles"]
    ]
    if ANNOT.get("enabled"):
        targets += per_contrast("results/{analysis}/convergence/{contrast}.convergence.tsv")
    return targets

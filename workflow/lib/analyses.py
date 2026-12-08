"""Resolve the analyses a configuration declares.

An analysis is a subset of the sample sheet with its own design and contrasts.
Download, trimming and quantification run once and every analysis shares them.
"""

import re

import pandas as pd

RESERVED_NAMES = {"salmon", "qc", "fastq", "trimmed", "scratch"}
SETTINGS = ("design", "min_count", "min_samples", "alpha", "lfc_shrink", "pca_group",
            "contrast_detection", "label_shuffles", "numeric_columns")
DEFAULT_CONTRAST_DETECTION = 0.75
METRIC_COLUMNS = (
    "read_pairs", "kept_fraction", "q30_rate", "duplication_rate", "insert_size_peak",
    "adapter_trimmed_fraction", "mapping_rate", "decoy_fraction", "filtered_fraction",
    "mapped_fragments", "rrna_fraction", "mito_fraction", "top_gene_fraction",
)


def design_terms(design):
    return set(re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", design or ""))


def holds_numbers(values):
    """True when R would read the column as numeric."""
    values = values.dropna().astype(str).str.strip()
    values = values[(values != "") & (values != "NA")]
    return bool(len(values)) and bool(pd.to_numeric(values, errors="coerce").notna().all())


def _as_list(value):
    return value if isinstance(value, list) else [value]


def resolve_analyses(config, samples):
    """Return {name: settings} with the runs and samples of each analysis.

    Without an `analyses` block there is one analysis, "main", built from the
    top-level `deseq2` and `contrasts` blocks.
    """
    base = config.get("deseq2") or {}
    declared = config.get("analyses") or {"main": {}}
    subject = config.get("subject_column")
    panels = set(config.get("marker_panels") or {})
    clash = sorted(panels & (set(samples.columns) | set(METRIC_COLUMNS)))
    if clash:
        raise ValueError(f"marker panel names collide with sample-sheet columns or library metrics: {clash}")
    invalid = sorted(p for p in panels if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", str(p)))
    if invalid:
        raise ValueError(f"marker panel names must be letters, digits and '_': {invalid}")
    if subject and subject not in samples.columns:
        raise ValueError(f"subject_column '{subject}' is not a column of the sample sheet")

    resolved = {}
    for name, spec in declared.items():
        name, spec = str(name), spec or {}
        if name in RESERVED_NAMES or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
            raise ValueError(
                f"analysis name '{name}' is not usable: use letters, digits, '_', '.', '-', "
                f"and none of {sorted(RESERVED_NAMES)}"
            )

        rows = samples
        for column, wanted in (spec.get("subset") or {}).items():
            if column not in samples.columns:
                raise ValueError(f"analysis '{name}': subset column '{column}' is not in the sample sheet")
            rows = rows[rows[column].isin([str(v) for v in _as_list(wanted)])]
        excluded = [str(s) for s in spec.get("exclude") or []]
        unknown = sorted(set(excluded) - set(rows["sample"]))
        if unknown:
            raise ValueError(f"analysis '{name}': excluded samples are not in the analysis: {unknown}")
        rows = rows[~rows["sample"].isin(excluded)]
        if rows.empty:
            raise ValueError(f"analysis '{name}' selects no samples")
        if rows["sample"].duplicated().any():
            repeated = sorted(rows.loc[rows["sample"].duplicated(), "sample"].unique())
            raise ValueError(
                f"analysis '{name}': sample names occur on more than one run: {repeated}. "
                "The workflow does not merge runs of one sample."
            )

        settings = {key: spec.get(key, base.get(key)) for key in SETTINGS}
        contrasts = spec["contrasts"] if "contrasts" in spec else config.get("contrasts")
        contrasts = contrasts or {}
        if not settings["design"]:
            if contrasts:
                raise ValueError(f"analysis '{name}' has contrasts and no design")
            settings["design"] = "~ 1"
        terms = design_terms(settings["design"])
        missing = sorted(terms - set(samples.columns) - set(METRIC_COLUMNS) - panels)
        if missing:
            raise ValueError(
                f"analysis '{name}': design terms {missing} are neither sample-sheet columns "
                "nor library metrics nor marker panels"
            )
        if settings["contrast_detection"] is None:
            settings["contrast_detection"] = DEFAULT_CONTRAST_DETECTION
        if not 0 <= float(settings["contrast_detection"]) <= 1:
            raise ValueError(f"analysis '{name}': contrast_detection must lie between 0 and 1")

        shuffles = settings["label_shuffles"] or 0
        if isinstance(shuffles, bool) or not isinstance(shuffles, int) or shuffles < 0:
            raise ValueError(f"analysis '{name}': label_shuffles must be a whole number, 0 or more")
        if shuffles and subject and subject in terms:
            raise ValueError(
                f"analysis '{name}': label_shuffles is set and the design holds the subject term "
                f"'{subject}'. Shuffling within subjects is not implemented; set label_shuffles: 0."
            )
        settings["label_shuffles"] = shuffles if contrasts else 0

        for label, contrast in contrasts.items():
            if not isinstance(contrast, list) or len(contrast) != 3:
                raise ValueError(
                    f"analysis '{name}', contrast '{label}': give [factor, numerator, denominator]"
                )
            factor, numerator, denominator = (str(v) for v in contrast)
            if factor not in samples.columns:
                raise ValueError(f"analysis '{name}', contrast '{label}': '{factor}' is not a sample-sheet column")
            if factor not in terms:
                raise ValueError(f"analysis '{name}', contrast '{label}': '{factor}' is not in the design {settings['design']}")
            levels = set(rows[factor])
            absent = [level for level in (numerator, denominator) if level not in levels]
            if absent:
                raise ValueError(
                    f"analysis '{name}', contrast '{label}': no sample has {factor} = {absent}"
                )

        declared_numeric = {str(k): str(v) for k, v in (settings["numeric_columns"] or {}).items()}
        unknown = sorted(set(declared_numeric) - set(samples.columns))
        if unknown:
            raise ValueError(f"analysis '{name}': numeric_columns names columns that are not in the sample sheet: {unknown}")
        factors = {str(c[0]) for c in contrasts.values()}
        undeclared = sorted(
            term for term in terms & set(samples.columns)
            if term not in factors and term != subject and term not in declared_numeric
            and holds_numbers(rows[term])
        )
        if undeclared:
            raise ValueError(
                f"analysis '{name}': the design term(s) {undeclared} hold numbers and no contrast uses them. "
                "Say how the model should read each one under deseq2.numeric_columns, for example "
                f"{{{undeclared[0]}: categorical}} for a batch code or {{{undeclared[0]}: continuous}} for a dose."
            )
        settings["categorical"] = sorted(factors | {c for c, kind in declared_numeric.items() if kind == "categorical"})
        settings["panel_genes"] = sorted({
            str(gene) for panel in terms & panels for gene in (config.get("marker_panels") or {})[panel]
        })

        if subject and contrasts and subject not in terms and not spec.get("allow_repeated_subjects"):
            counts = rows[subject].value_counts()
            repeated = sorted(counts[counts > 1].index)
            if repeated:
                raise ValueError(
                    f"analysis '{name}': {len(repeated)} values of '{subject}' have more than one "
                    f"sample (for example {repeated[:3]}), and the design {settings['design']} has no "
                    f"'{subject}' term. The model would treat samples of one subject as independent. "
                    "Subset the analysis, add the term, or set allow_repeated_subjects: true."
                )

        if not settings["pca_group"]:
            settings["pca_group"] = next(iter(contrasts.values()))[0] if contrasts else None
        resolved[name] = dict(
            settings,
            contrasts={str(k): [str(v) for v in c] for k, c in contrasts.items()},
            runs=rows["run"].tolist(),
            samples=rows["sample"].tolist(),
            subject=subject,
        )
    return resolved

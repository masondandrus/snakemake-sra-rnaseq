"""Multi-evidence convergence over a config-declared set of evidence axes.

Every axis, whatever its origin, is normalised to the same contract: a TSV with
a gene_id and/or gene_symbol column plus metadata prefixed with the axis name,
and a sibling provenance JSON declaring the join key, the species, and whether
the axis is usable. convergence.R then consumes N of them without knowing what
any of them are, so adding a line of evidence is a config entry.

Dispatch by type uses the same wildcard-scoping pattern as the paired/single
FASTQ rules: each rule constrains {axis} to the axis names of its own type, so
the DAG resolves statically from config with no ruleorder.
"""

wildcard_constraints:
    axis=axis_constraint([a["name"] for a in AXES]),


# ---------------------------------------------------------------------------
# Internal axes, derived from this workflow's own outputs
# ---------------------------------------------------------------------------
rule axis_deseq2:
    input:
        src="results/{analysis}/deseq2/{contrast}.results.tsv",
        helpers=script_lib("module_trait.R"),
    output:
        tsv="results/{analysis}/convergence/{contrast}.axis.{axis}.tsv",
        provenance="results/{analysis}/convergence/{contrast}.axis.{axis}.provenance.json",
        background="results/{analysis}/convergence/{contrast}.axis.{axis}.background.tsv",
    log:
        "logs/{analysis}/annotation/{contrast}.axis.{axis}.log",
    wildcard_constraints:
        axis=axis_constraint(axes_of_type("deseq2")),
    params:
        axis=lambda w: w.axis,
        type="deseq2",
        species=lambda w: AXIS_BY_NAME[w.axis].get("species") or ANNOT["species"],
        opts=lambda w: AXIS_BY_NAME[w.axis],
    conda:
        "../envs/annotate.yaml"
    script:
        "../scripts/axis_internal.R"


rule axis_wgcna:
    """Hub genes of the modules associated with this contrast. The association
    is fitted with the DESeq2 design formula and corrected across modules."""
    input:
        src="results/{analysis}/wgcna/modules.tsv",
        eigengenes="results/{analysis}/wgcna/eigengenes.tsv",
        src_provenance="results/{analysis}/wgcna/provenance.json",
        dds="results/{analysis}/deseq2/dds.rds",
        helpers=script_lib("module_trait.R"),
    output:
        tsv="results/{analysis}/convergence/{contrast}.axis.{axis}.tsv",
        provenance="results/{analysis}/convergence/{contrast}.axis.{axis}.provenance.json",
        background="results/{analysis}/convergence/{contrast}.axis.{axis}.background.tsv",
        module_trait="results/{analysis}/wgcna/{contrast}.{axis}.module_trait.tsv",
    log:
        "logs/{analysis}/annotation/{contrast}.axis.{axis}.log",
    wildcard_constraints:
        axis=axis_constraint(axes_of_type("wgcna")),
    params:
        axis=lambda w: w.axis,
        type="wgcna",
        species=lambda w: AXIS_BY_NAME[w.axis].get("species") or ANNOT["species"],
        opts=lambda w: AXIS_BY_NAME[w.axis],
        contrast=contrast_of,
        design=analysis_value("design"),
        kme_threshold=WGCNA_OPTS.get("kme_threshold", 0.8),
        module_alpha=WGCNA_OPTS.get("module_alpha", 0.05),
    conda:
        "../envs/annotate.yaml"
    script:
        "../scripts/axis_internal.R"


rule wgcna:
    """Co-expression modules, eigengenes and kME, built once per analysis from all of its samples,
    after design terms that no contrast uses are removed from the expression values.
    Below wgcna.min_samples the rule writes empty tables and records why."""
    input:
        vst="results/{analysis}/deseq2/vst.rds",
        helpers=script_lib("remove_terms.R"),
    output:
        modules="results/{analysis}/wgcna/modules.tsv",
        eigengenes="results/{analysis}/wgcna/eigengenes.tsv",
        soft_threshold="results/{analysis}/wgcna/soft_threshold.tsv",
        plot=report("results/{analysis}/wgcna/modules.png", category="Co-expression"),
        provenance="results/{analysis}/wgcna/provenance.json",
    log:
        "logs/{analysis}/annotation/wgcna.log",
    params:
        min_samples=WGCNA_OPTS.get("min_samples", 15),
        n_top_genes=WGCNA_OPTS.get("n_top_genes", 5000),
        min_module_size=WGCNA_OPTS.get("min_module_size", 30),
        scale_free_r2=WGCNA_OPTS.get("scale_free_r2", 0.8),
        power=WGCNA_OPTS.get("power", "auto"),
        remove_covariates=WGCNA_OPTS.get("remove_covariates", True),
        design=analysis_value("design"),
        factors=lambda w: sorted({c[0] for c in ANALYSES[w.analysis]["contrasts"].values()}),
    conda:
        "../envs/annotate.yaml"
    threads: 8
    resources:
        mem_mb=16000,
    script:
        "../scripts/wgcna.R"


# ---------------------------------------------------------------------------
# External axes, cached under resources/annotation/
# ---------------------------------------------------------------------------
rule axis_eqtl:
    """Region-matched cis-eQTL genes. GTEx by default; RatGTEx covers the brain
    regions the addiction literature uses (NAcc, IL, PL, OFC, LHb, pVTA, RMTg,
    BLA) and is the right choice for rat work."""
    input:
        script=workflow.source_path("../scripts/fetch_eqtl.py"),
        table=local_eqtl_table,
    output:
        tsv="resources/annotation/axis.{axis}.tsv",
        provenance="resources/annotation/axis.{axis}.provenance.json",
    log:
        "logs/annotation/axis.{axis}.log",
    wildcard_constraints:
        axis=axis_constraint(axes_of_type("eqtl")),
    params:
        source=lambda w: AXIS_BY_NAME[w.axis].get("source", "gtex"),
        region=lambda w: AXIS_BY_NAME[w.axis]["region"],
        qval=lambda w: AXIS_BY_NAME[w.axis].get("qval", 0.05),
        statistic=lambda w: cli_opt("--statistic", AXIS_BY_NAME[w.axis].get("statistic")),
        pvalue=lambda w: cli_opt("--pvalue", AXIS_BY_NAME[w.axis].get("pvalue")),
        url=lambda w: cli_opt("--url", AXIS_BY_NAME[w.axis].get("url")),
        species=lambda w: cli_opt("--species", AXIS_BY_NAME[w.axis].get("species")),
    conda:
        "../envs/annotate.yaml"
    retries: 2
    shell:
        "python {input.script:q} "
        "--axis {wildcards.axis} --source {params.source} "
        "--region {params.region:q} --qval {params.qval} {params.statistic} {params.pvalue} "
        "{params.url} {params.species} "
        "--out {output.tsv} --provenance {output.provenance} > {log} 2>&1"


rule axis_gwas:
    """Genes mapped to trait-associated variants in the NHGRI-EBI GWAS Catalog.
    Proximity-based, not fine-mapped — see docs/convergence.md."""
    input:
        script=workflow.source_path("../scripts/fetch_gwas.py"),
    output:
        tsv="resources/annotation/axis.{axis}.tsv",
        provenance="resources/annotation/axis.{axis}.provenance.json",
    log:
        "logs/annotation/axis.{axis}.log",
    wildcard_constraints:
        axis=axis_constraint(axes_of_type("gwas")),
    params:
        traits=lambda w: AXIS_BY_NAME[w.axis]["traits"],
        pvalue=lambda w: AXIS_BY_NAME[w.axis].get("pvalue", 5e-8),
        species=lambda w: cli_opt("--species", AXIS_BY_NAME[w.axis].get("species")),
    conda:
        "../envs/annotate.yaml"
    retries: 2
    shell:
        "python {input.script:q} "
        "--axis {wildcards.axis} --traits {params.traits:q} "
        "--pvalue {params.pvalue} {params.species} "
        "--out {output.tsv} --provenance {output.provenance} > {log} 2>&1"


rule axis_file:
    """Any gene list you supply: differential ATAC peaks, CUT&RUN targets, a
    druggable-genome list, cell-type markers, hits from a previous study."""
    input:
        script=workflow.source_path("../scripts/axis_from_file.py"),
        table=lambda w: AXIS_BY_NAME[w.axis]["path"],
    output:
        tsv="resources/annotation/axis.{axis}.tsv",
        provenance="resources/annotation/axis.{axis}.provenance.json",
    log:
        "logs/annotation/axis.{axis}.log",
    wildcard_constraints:
        axis=axis_constraint(axes_of_type("file")),
    params:
        species=lambda w: AXIS_BY_NAME[w.axis].get("species") or ANNOT["species"],
    conda:
        "../envs/annotate.yaml"
    shell:
        "python {input.script:q} "
        "--axis {wildcards.axis} --path {input.table:q} "
        "--species {params.species:q} "
        "--out {output.tsv} --provenance {output.provenance} > {log} 2>&1"


# ---------------------------------------------------------------------------
# Convergence
# ---------------------------------------------------------------------------
rule convergence:
    """Gene-level state on every axis, the overlap of each axis with the
    reference axis, and the table of genes with any evidence."""
    input:
        results="results/{analysis}/deseq2/{contrast}.results.tsv",
        axes=axis_inputs,
        provenance=axis_provenance,
        backgrounds=lambda w: [
            axis_path(a["name"], w.analysis, w.contrast, "background.tsv")
            for a in AXES if a["type"] in INTERNAL_TYPES
        ],
        orthologs=[ortholog_path(s) for s in ortholog_targets()],
        ortholog_provenance=[
            ortholog_path(s, "provenance.json") for s in ortholog_targets()
        ],
        helpers=script_lib("convergence_lib.R"),
    output:
        tsv="results/{analysis}/convergence/{contrast}.convergence.tsv",
        matches="results/{analysis}/convergence/{contrast}.matches.tsv",
        overlap="results/{analysis}/convergence/{contrast}.overlap.tsv",
        plot=report("results/{analysis}/convergence/{contrast}.upset.png", category="Convergence"),
        provenance="results/{analysis}/convergence/{contrast}.provenance.json",
    log:
        "logs/{analysis}/annotation/convergence.{contrast}.log",
    params:
        species=ANNOT.get("species"),
        orthologs=ANNOT.get("orthologs", True),
        require=ANNOT.get("require", []),
        reference=reference_axis(),
        background_axes=[a["name"] for a in AXES if a["type"] in INTERNAL_TYPES],
        ortholog_species=ortholog_targets(),
    conda:
        "../envs/annotate.yaml"
    threads: 2
    resources:
        mem_mb=8000,
    script:
        "../scripts/convergence.R"


rule orthologs:
    """Ortholog table for one pair of species, fetched once and kept under
    resources/annotation with the service version."""
    input:
        tx2gene="resources/reference/tx2gene.tsv",
        helpers=script_lib("ortholog_chunks.R"),
    output:
        tsv="resources/annotation/orthologs.{src}_to_{dst}.tsv",
        provenance="resources/annotation/orthologs.{src}_to_{dst}.provenance.json",
    log:
        "logs/annotation/orthologs.{src}_to_{dst}.log",
    wildcard_constraints:
        src="[a-z]+",
        dst="[a-z]+",
    retries: 2
    conda:
        "../envs/annotate.yaml"
    script:
        "../scripts/fetch_orthologs.R"

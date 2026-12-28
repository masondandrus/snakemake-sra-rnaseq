"""Differential expression with DESeq2, once per analysis."""


rule deseq2_init:
    """Model fit, variance-stabilized counts, principal components and their
    association with sample-sheet columns and library metrics. An analysis
    without contrasts gets size factors and the diagnostics, and no model fit.
    Library metrics of a sample with several runs are combined per sample."""
    input:
        txi="results/{analysis}/counts/txi.rds",
        samples=config["samples"],
        metrics="results/qc/library_metrics.tsv",
        markers="results/{analysis}/counts/marker_scores.tsv",
        helpers=script_lib("pc_association.R", "collapse_runs.R", "column_types.R"),
    output:
        dds="results/{analysis}/deseq2/dds.rds",
        vst="results/{analysis}/deseq2/vst.rds",
        pca=report("results/{analysis}/deseq2/pca.png", category="Diagnostics"),
        scores="results/{analysis}/deseq2/pca_scores.tsv",
        associations="results/{analysis}/deseq2/pc_associations.tsv",
    log:
        "logs/{analysis}/deseq2/init.log",
    params:
        design=analysis_value("design"),
        min_count=analysis_value("min_count"),
        min_samples=analysis_value("min_samples"),
        pca_group=analysis_value("pca_group"),
        subject=analysis_value("subject"),
        factors=analysis_value("categorical"),
        continuous=analysis_value("continuous"),
        fit=lambda w: bool(ANALYSES[w.analysis]["contrasts"]),
    conda:
        "../envs/deseq2.yaml"
    threads: 1
    resources:
        mem_mb=16000,
    script:
        "../scripts/deseq2_init.R"


rule deseq2_results:
    input:
        dds="results/{analysis}/deseq2/dds.rds",
        tx2gene="resources/reference/tx2gene.tsv",
        helpers=script_lib("results_table.R", "contrast_test.R"),
    output:
        tsv="results/{analysis}/deseq2/{contrast}.results.tsv",
        ma=report("results/{analysis}/deseq2/{contrast}.ma.png", category="Differential expression"),
    log:
        "logs/{analysis}/deseq2/{contrast}.log",
    params:
        contrast=contrast_of,
        alpha=analysis_value("alpha"),
        shrink=analysis_value("lfc_shrink"),
        min_count=analysis_value("min_count"),
        detection=analysis_value("contrast_detection"),
        panel_genes=analysis_value("panel_genes"),
    conda:
        "../envs/deseq2.yaml"
    threads: 1
    resources:
        mem_mb=16000,
    script:
        "../scripts/deseq2_results.R"


rule label_shuffle:
    """For each contrast, refit the analysis with the labels of its two groups
    shuffled among their samples and count genes at the analysis alpha. Runs
    for an analysis with deseq2.label_shuffles above 0."""
    input:
        dds="results/{analysis}/deseq2/dds.rds",
        helpers=script_lib("results_table.R", "contrast_test.R", "label_shuffle.R"),
    output:
        tsv="results/{analysis}/deseq2/label_shuffle.tsv",
        summary="results/{analysis}/deseq2/label_shuffle_summary.tsv",
    log:
        "logs/{analysis}/deseq2/label_shuffle.log",
    params:
        contrasts=analysis_value("contrasts"),
        shuffles=analysis_value("label_shuffles"),
        alpha=analysis_value("alpha"),
        min_count=analysis_value("min_count"),
        detection=analysis_value("contrast_detection"),
    conda:
        "../envs/deseq2.yaml"
    threads: 8
    resources:
        mem_mb=16000,
    script:
        "../scripts/label_shuffle.R"


rule fgsea:
    """Rank-based enrichment on every tested gene, ranked by the stat column
    of the results table (Wald statistic, or likelihood ratio quantile).
    The gene sets come from msigdbr, or from enrichment.gene_sets_file."""
    input:
        results="results/{analysis}/deseq2/{contrast}.results.tsv",
        gene_sets=ENRICH.get("gene_sets_file") or [],
        helpers=script_lib("ranking.R", "gene_sets.R"),
    output:
        tsv="results/{analysis}/enrichment/{contrast}.gsea.tsv",
        ranks="results/{analysis}/enrichment/{contrast}.ranks.tsv",
        plot=report("results/{analysis}/enrichment/{contrast}.gsea.png", category="Enrichment"),
    log:
        "logs/{analysis}/fgsea/{contrast}.log",
    params:
        species=ENRICH["species"],
        min_size=ENRICH.get("min_size", 15),
        max_size=ENRICH.get("max_size", 500),
    conda:
        "../envs/report.yaml"
    threads: 4
    resources:
        mem_mb=8000,
    script:
        "../scripts/fgsea.R"


rule report_html:
    input:
        dds="results/{analysis}/deseq2/dds.rds",
        vst="results/{analysis}/deseq2/vst.rds",
        results="results/{analysis}/deseq2/{contrast}.results.tsv",
        gsea="results/{analysis}/enrichment/{contrast}.gsea.tsv",
        gsea_plot="results/{analysis}/enrichment/{contrast}.gsea.png",
        associations="results/{analysis}/deseq2/pc_associations.tsv",
        shuffles=lambda w: (
            ["results/{analysis}/deseq2/label_shuffle_summary.tsv"]
            if ANALYSES[w.analysis]["label_shuffles"] else []
        ),
    output:
        report("results/{analysis}/report/{contrast}.report.html", category="Report"),
    log:
        "logs/{analysis}/report/{contrast}.log",
    params:
        analysis=lambda w: w.analysis,
        contrast=contrast_of,
        alpha=analysis_value("alpha"),
    conda:
        "../envs/report.yaml"
    threads: 2
    resources:
        mem_mb=8000,
    script:
        "../scripts/report.Rmd"

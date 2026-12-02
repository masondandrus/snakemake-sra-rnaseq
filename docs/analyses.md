# Analyses

An analysis is a subset of the sample sheet with its own design and contrasts.
Download, trimming and quantification run once for the whole sample sheet.
Counts, the model, enrichment, the co-expression network, convergence and the
reports run once per analysis and write under `results/<analysis>/`.

## Declaring analyses

```yaml
deseq2:                      # defaults for every analysis
  design: "~ group"
  min_count: 10
  min_samples: 7
  alpha: 0.05
  lfc_shrink: "apeglm"

contrasts:                   # default contrasts for every analysis
  H24_vs_S24: ["group", "H24", "S24"]

subject_column: "mouse_id"

analyses:
  BLA:
    subset: {brain_region: "BLA"}
  NAc:
    subset: {brain_region: ["NAc"]}
    exclude: ["NAc_HS_m13"]
    design: "~ insert_class + group"
  all_libraries:
    contrasts: {}
    design: "~ 1"
    pca_group: "brain_region"
```

| Key | Meaning |
|---|---|
| `subset` | Column and value, or column and list of values. Several columns narrow the subset together. |
| `exclude` | Sample names to leave out. A name that the subset does not hold is an error. |
| `design`, `min_count`, `min_samples`, `alpha`, `lfc_shrink`, `pca_group` | Override the `deseq2` block for this analysis. |
| `contrasts` | Replaces the top-level `contrasts` for this analysis. `{}` makes the analysis descriptive. |
| `allow_repeated_subjects` | Turns the subject check off for this analysis. |

Without an `analyses` block the workflow runs one analysis, `main`, over every
row of the sample sheet.

A descriptive analysis has no contrasts. It gets counts, size factors, the
variance-stabilized matrix, the PCA and the component screen, and no model. Its
use is to look across subsets: in a study with two regions per animal, a
library that sits with the other region's libraries is probably mislabeled.

## Checks before any job runs

`workflow/lib/analyses.py` resolves the block when Snakemake reads the
workflow, and stops with a message that names the analysis and the problem
when:

- a subset column or a design term is not in the sample sheet (a design term
  may also be a library metric);
- a subset or an exclusion leaves no samples, or names a sample that is absent;
- a contrast's factor is not in the design, or no sample in the analysis has
  the numerator or the denominator;
- one sample name occurs on more than one run (the workflow does not merge runs);
- `subject_column` is set, the analysis has contrasts, a subject has more than
  one sample, and the design has no term for the subject column.

The last check exists because a model over two tissues of the same animals
treats dependent samples as independent and reports p-values that are too
small.

## Library metrics

`results/qc/library_metrics.tsv` has one row per library:

| Column | Source |
|---|---|
| `read_pairs` | fastp, before trimming (reads for a single-end library) |
| `kept_fraction`, `q30_rate`, `duplication_rate`, `insert_size_peak`, `adapter_trimmed_fraction` | fastp |
| `mapping_rate`, `mapped_fragments`, `library_type` | salmon |
| `decoy_fraction` | salmon: fragments that aligned best to the genome decoy, as a share of fragments processed |
| `filtered_fraction` | salmon: fragments whose alignments all scored below the threshold |
| `rrna_fraction`, `mito_fraction` | share of assigned reads in ribosomal RNA transcripts and in mitochondrial genes |
| `top_gene`, `top_gene_fraction` | the gene with the most assigned reads, and its share |

A low mapping rate with a high decoy fraction points to reads from introns or
from genomic DNA. A low mapping rate with a low decoy fraction points to reads
that are not from the reference at all.

A design may name a numeric metric as a covariate.

## Component screen

For each analysis the workflow takes the first five principal components of
the 500 most variable genes and regresses each component on every sample-sheet
column and every library metric, one at a time.
`results/<analysis>/deseq2/pc_associations.tsv` holds R-squared, the p-value
and the Benjamini-Hochberg adjusted p-value for every pair, and the report of
each contrast lists the pairs at padj < 0.05. `pca_scores.tsv` holds the
scores.

The screen leaves out constant columns and identifier-like text columns (more
distinct values than half the samples). It tests one variable at a time, so
two correlated variables both appear; it does not say which one acts.

## Marker panels

A dissection can take in tissue next to its target: choroid plexus beside the
amygdala, cortex beside the nucleus accumbens. Bulk RNA-seq then measures how
much of that tissue each sample holds, and a group with more of it shows
"differential expression" of that tissue's genes.

```yaml
marker_panels:
  choroid_plexus: ["Ttr", "Folr1", "Prlr", "Kl", "Clic6", "Kcnj13"]
```

For every analysis, `results/<analysis>/counts/marker_scores.tsv` holds one
score per sample and panel: the mean over the panel's genes of log2(TPM + 1),
standardized across the samples of the analysis. A panel needs two genes that
vary. The component screen tests every score, and a design may name a panel
(`design: "~ choroid_plexus + group"`).

A score in the design removes what the panel explains, including any true
effect of the treatment on those genes. Report the adjusted and the unadjusted
analysis side by side; two entries of the `analyses` block with the same
subset do that.

## Detection rule per contrast

The pre-filter keeps a gene that reaches `min_count` in `min_samples` samples
of the analysis. In a study with six groups, a gene with counts in seven
scattered samples passes. Within one contrast such a gene can have zero
counts in every sample of one group and counts in two or three samples of the
other. DESeq2's Wald test then reports a log2 fold change beyond 20 and a very
small p-value (DESeq2 1.42.0; `tests/unit` and the study notes for GSE228031
hold examples).

So each contrast counts, over the samples of its two groups, how many reach
`min_count`. A gene enters the test when that number is at least
`contrast_detection` (default 0.75) times the size of the smaller group,
rounded up. The count ignores which of the two groups a sample is in. A gene
below the requirement keeps its row with `padj_status = low_detection`, its
Wald statistic and p-value, and no adjusted p-value; the enrichment ranking
leaves it out. Every row carries `n_detected_numerator` and
`n_detected_denominator`.

A gene can pass that count and still have zero counts in every sample of one
group. Its fold change has no finite estimate, and its Wald p-value depends on
the rest of the design. In GSE228031 one gene has counts of 69, 30, 21, 0, 0,
30, 49 and 14 in the eight accumbens libraries of one group and zero in all
eight of the other. With the design `~ group` DESeq2 1.42.0 reports
p = 0.007 for it; with two continuous terms added, p = 7e-32. Such a gene
gets `padj_status = zero_in_one_group` and no adjusted p-value.

The row is still the place to find a real on/off gene, such as a Y-linked
gene in a contrast of the sexes. It carries the two detection counts and
`detection_p`, the two-sided Fisher exact p-value for those counts (0.007 for
6 of 8 against 0 of 8; 0.00016 for 8 of 8 against 0 of 8). `detection_p` is
not adjusted for the number of genes.

Requiring detection in 75% of one group, and then testing the gene, was
considered and rejected: the gene above meets that requirement. The study
notes for GSE228031 hold the comparison of the two rules under shuffled group
labels.

## Results that rest on one library

DESeq2 computes a Cook's distance for every gene in every sample. In a design
that holds only factors, DESeq2 uses those distances itself: it replaces an
outlier count when a group has seven or more samples, and it withholds the
p-value otherwise (`padj_status = count_outlier`). In a design that holds a
continuous term, such as a marker score, DESeq2 does neither, and one extreme
library can produce a small adjusted p-value.

Every row of a results table therefore carries four columns, computed over
the samples of the contrast's two groups:

| Column | Content |
|---|---|
| `max_cooks` | the largest Cook's distance among those samples |
| `max_cooks_sample` | the sample that holds it |
| `top_sample_share` | the largest share that one sample holds of the gene's normalized counts |
| `cooks_outlier` | `TRUE` when `max_cooks` exceeds DESeq2's own threshold, the 99th percentile of F(p, m - p) for p model coefficients and m samples |

Cook's distance loses sensitivity in a small analysis, because one extreme
count raises the gene's dispersion estimate. In the test fixture, one library
with more than 30 times the count of any other has a distance of 0.2 in an
analysis of 7 samples and 77 in an analysis of 16. `top_sample_share` does
not depend on the fit (0.93 and 0.83 in those two analyses); read both
columns.

The workflow does not remove a flagged gene. The contrast's log and the HTML
report state how many genes at the chosen adjusted p-value carry the flag, and
the log lists them. In GSE228031 the flag marks two of the 13 genes of the
adjusted models, the same two that inspection of single libraries had found
(`docs/studies/GSE228031.md`).

## Shuffled labels

`deseq2.label_shuffles: N` (or the same key inside one analysis) refits the
model N times. Each refit permutes the contrast factors together among the
samples of the analysis and leaves every other column, including the
covariates of the design, with its sample. Shuffle i uses seed i, so a rerun
gives the same tables. Each refit applies the detection rules and the
analysis alpha, exactly as the real fit does.

`results/{analysis}/deseq2/label_shuffle.tsv` holds one row per refit and
contrast: genes tested, genes at the adjusted p-value threshold, how many of
those carry the Cook's distance flag, and the share of p-values below 0.05.
`label_shuffle_summary.tsv` holds one row per contrast and one for their sum:

| Column | Content |
|---|---|
| `hits_real` | genes under the real labels |
| `shuffles` | refits that could be fitted |
| `shuffles_with_any_hit` | refits with at least one gene |
| `shuffles_with_at_least_real` | refits with at least as many genes as the real labels |
| `median_hits_shuffled`, `max_hits_shuffled` | the middle and the largest shuffled count |

The HTML report of each contrast prints the summary.

How to read it. A method that controls the false discovery rate should give
any gene at all in about 5% of refits. A dataset with strong unmodeled
structure gives more, because a shuffle that happens to align with that
structure produces a long list. The summary therefore shows how many genes
the real labels must give before the result stands above the dataset's own
background. The rule does not change any p-value.

Limits. A shuffle that makes the design matrix rank-deficient is recorded
with its error message and left out of the summary. The workflow stops when
`label_shuffles` is set for a design that holds the subject term, because
shuffling within subjects is not implemented. With N refits, the smallest
share the summary can show is 1 in N.


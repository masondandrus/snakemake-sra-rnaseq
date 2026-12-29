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
| `design`, `min_count`, `min_samples`, `alpha`, `lfc_shrink`, `pca_group`, `contrast_detection`, `label_shuffles`, `numeric_columns` | Override the `deseq2` block for this analysis. An analysis that sets `numeric_columns` replaces the whole map. |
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
- the runs of one sample have different `library_layout` values;
- a design term, a contrast factor, a subset column, `pca_group` or
  `subject_column` is a column whose value differs between the runs of one
  sample (see [Samples with several runs](#samples-with-several-runs));
- `subject_column` is set, the analysis has contrasts, a subject has more than
  one sample, and the design has no term for the subject column;
- a design term is a sample-sheet column that holds only numbers, no contrast
  uses it, and `deseq2.numeric_columns` does not say how to read it.

The subject check exists because a model over two tissues of the same animals
treats dependent samples as independent and reports p-values that are too
small.

The numeric check exists because R reads a batch coded 1, 2, 3 as a number,
and the model then fits one slope across the batches where the analyst meant
three levels. The configuration must say which reading is meant:

```yaml
deseq2:
  design: "~ batch + dose + group"
  numeric_columns: {batch: categorical, dose: continuous}
```

Library metrics and marker scores are continuous by nature and need no entry.
A column that a contrast uses, and the subject column, are always categorical.
The log of the model fit lists every design term with the reading it got.

## Library metrics

`results/qc/library_metrics.tsv` has one row per run:

| Column | Source |
|---|---|
| `read_pairs` | fastp, before trimming (reads for a single-end library) |
| `kept_fraction`, `q30_rate`, `duplication_rate`, `insert_size_peak`, `adapter_trimmed_fraction` | fastp |
| `mapping_rate`, `mapped_fragments`, `library_type` | salmon |
| `decoy_fraction` | salmon: fragments that share a k-mer with a transcript and aligned better to the genome decoy, as a share of fragments processed |
| `filtered_fraction` | salmon: fragments whose alignments all scored below the threshold |
| `rrna_fraction`, `mito_fraction` | share of assigned reads in ribosomal RNA transcripts and in mitochondrial genes |
| `top_gene`, `top_gene_fraction` | the gene with the most assigned reads, and its share |

A low mapping rate with a high decoy fraction points to reads from introns or
from genomic DNA. A low decoy fraction does not rule them out: salmon counts a
fragment without any k-mer from a transcript as unmapped and not as a decoy
fragment, even when the genome holds its sequence. Reads from the inside of an
intron and reads from another species therefore look alike in this table.

A design may name a numeric metric as a covariate.

## Differences between two runs

Two runs of salmon on the same reads, with the same version, index and
options, give slightly different estimates. salmon reads fragments in the
background, so their order changes from run to run, and with it the starting
point of the estimation. Its author describes this as intended and advises
measuring the uncertainty instead of hiding it
([salmon issue 613](https://github.com/COMBINE-lab/salmon/issues/613)). One
thread does not remove the effect: two runs with one thread on a library of the
read-level test (salmon 1.10.2) differed in 34 of 116 expressed transcripts, by less than half
a read each.

Most genes barely move. A gene whose reads fit several transcripts equally well
can move a lot. In two runs of GSE42805, 79 of 24,285 tested genes changed by
more than 10% in at least one library, and two genes crossed the threshold of
the gene list for that reason ([studies/GSE42805.md](studies/GSE42805.md)).

- Keep `results/salmon/`. Every step after it gave identical gene lists when
  it ran twice on the same quantification (GSE228031, 2026-12-08 and
  2026-12-28).
- Compare two runs with a tolerance, and do not expect equal p-values.
- Before you follow up a single gene, quantify the reads a second time in a
  new folder and check that the gene stays.

salmon can measure this uncertainty with `--numGibbsSamples`. The workflow does
not use such samples: `tximport` drops them, and DESeq2 tests the point
estimates.

## Samples with several runs

A sequencing center often splits one library over several lanes, and the
Sequence Read Archive then holds several runs for one sample. The sample sheet
has one row per run. Rows with the same `sample` name form one sample:

```
run         sample  group  library_layout  spots
SRR0000001  BLA_m1  H24    PAIRED          21500000
SRR0000002  BLA_m1  H24    PAIRED          19800000
SRR0000003  BLA_m2  S24    PAIRED          40200000
```

The workflow downloads, trims and quantifies each run separately, so every
path under `results/fastq/`, `results/qc/` and `results/salmon/` names a run.
The `tximport` rule imports every run of an analysis with
`countsFromAbundance = "lengthScaledTPM"` and then merges the runs of each
sample (`workflow/scripts/lib/collapse_runs.R`):

| Quantity | Value for a sample with several runs |
|---|---|
| Gene counts | The sum of the runs' counts. |
| Transcripts per million (TPM) | The mean of the runs' values, weighted by each run's total count. |
| Average transcript length | The mean of the runs' values, weighted by the gene's count in each run. A gene without counts in the sample takes the weights of the TPM row. |

`gene_counts.tsv`, `gene_tpm.tsv`, `marker_scores.tsv`, the DESeq2 column
data, the component screen, the co-expression network and the label shuffles
hold one column or one row per sample. In the column data, `run` lists the
runs of a sample, joined by `;`. DESeq2 reads the counts only; it does not use
the length matrix of length-scaled counts.

When every sample has one run, the merge functions return their input
unchanged. In a sheet that mixes both kinds, a sample with one run keeps its
imported values. tximport scales the counts before the merge, with each gene's
mean length over all imported runs, so a sample with two runs enters that mean
twice.

`results/qc/library_metrics.tsv` keeps one row per run. The model and the
component screen need one value per sample, so `deseq2_init` combines the rows
of a sample with several runs:

| Metric | Value for a sample with several runs |
|---|---|
| `read_pairs`, `mapped_fragments` | The sum over the runs. |
| Every other numeric metric (rates, fractions, `insert_size_peak`) | The mean over the runs, weighted by `read_pairs`. |
| `library_type`, `top_gene` | The value of the run with the most `read_pairs`. |

A metric that one run lacks is missing for the sample. When one run lacks
`read_pairs`, the sample has no averages and no text values.

What the sample sheet may and may not hold:

- A run appears once. A second row for the same run stops the workflow.
- All runs of one sample have the same `library_layout`.
- A column may differ between the runs of one sample, for example `spots` or
  a lane number. Such a column describes runs. The workflow stops before any
  job when a design, a contrast, a `subset`, `pca_group` or `subject_column`
  names it, and the message names the column and a sample. The column data
  and the component screen leave the column out, and the log of `deseq2_init`
  lists it.
- Every other column holds one value per sample and works as before.
- `exclude` takes sample names and removes every run of a named sample.
- The subject check counts samples per subject. Two runs of one sample count
  as one sample.

`geo_sample_sheet.py` gives the runs of one Gene Expression Omnibus sample the
same sample name. `fetch_sra_metadata.py` (experimental) appends `_1`, `_2`
and so on to a repeated sample name, so each run becomes its own sample; edit
the names in its sheet to merge the runs.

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

The score is computed from the same expression values that the model then
tests. For the panel's own genes the test is circular: each is tested with an
average of itself and its neighbors as a covariate. The results table marks
those genes with `in_design_panel = TRUE`; do not interpret their p-values.

The panels in `config/studies/GSE228031/config.yaml` were written by hand from
commonly used marker genes. No reference atlas backs them.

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

The default of 0.75 was chosen on GSE228031, after that study showed the
problem. No second dataset has tested it.

## Genes at zero in one group

A gene can pass that count and still have zero counts in every sample of one
group. Its fold change has no finite estimate, and its Wald p-value depends on
the rest of the design. In GSE228031 one gene has counts of 69, 30, 21, 0, 0,
30, 49 and 14 in the eight accumbens libraries of one group and zero in all
eight of the other. With the design `~ group` DESeq2 1.42.0 reports a Wald
p-value of 0.007 for it; with two continuous terms added, 7e-32.

Such a gene gets a likelihood ratio test in place of the Wald test: the full
design against the design without the coefficient of this contrast, with the
dispersion of the full fit. For the gene above that test gives p = 0.037 under
the design with the two continuous terms.

The likelihood ratio test has a weakness of its own. The count model reads
eight zeros in one group as strong evidence, and it cannot tell a gene that
is off in that group from a gene that is expressed in scattered samples and
happens to miss the group. When the analysis holds only the two groups of the
contrast, no other group shows the model how scattered the gene is.
In a simulation of 40 datasets with two groups of 8, in which 3,000 genes were
switched on in each sample at random with no group effect, 18 genes had zero
counts in one whole group, and the likelihood ratio test alone made all 18 of
them hits at padj < 0.05 (`analysis/checks/zero_in_one_group_null_simulation.R`).

The workflow therefore bounds the p-value of such a gene from below by the
exact p-value of its detection counts: `pvalue` is the larger of the
likelihood ratio p-value and `detection_p`, the two-sided Fisher exact
p-value for detected against undetected samples in the two groups. The larger
of two p-values is valid whenever one of them is. In the simulation above
none of the 18 genes is a hit under this rule. The gene then joins the
Benjamini-Hochberg adjustment of its contrast. DESeq2's independent filtering
applies to it as to the other genes: it loses its adjusted p-value when its
`baseMean` lies below the cutoff that DESeq2 chose, and DESeq2 chooses none
when filtering would not add rejections.

The bound has a cost. The exact p-value cannot be smaller than
2 / choose(n1 + n2, n1): 0.00016 for 8 against 8, 0.1 for 3 against 3. With
small groups a gene at zero in one group cannot reach the adjusted threshold,
however large its counts in the other group are. A Y-linked gene in a
contrast of the sexes with three animals per sex is such a gene. Its row
shows `test = lrt`, the detection counts and both p-values, and the log of
the contrast names it; read these genes one by one.

In the results table such a gene has:

| Column | Content |
|---|---|
| `test` | `lrt` (every other gene: `wald`) |
| `zero_in_one_group` | `TRUE` |
| `lrt_pvalue` | the likelihood ratio p-value |
| `detection_p` | the two-sided Fisher exact p-value for the detection counts (0.007 for 6 of 8 against 0 of 8) |
| `pvalue` | the larger of the two |
| `padj` | from the joint adjustment |
| `stat` | the normal quantile that corresponds to `pvalue`, negative when the numerator group is the one at zero and positive when the denominator group is, so that the enrichment ranking has one scale |
| `log2FoldChange`, `lfcSE` | empty: the estimate is not finite |
| `log2FoldChange_unshrunk` | the fitted value, which is large and arbitrary |

The report lists such genes under the volcano plot, which cannot show them.

Limits. The likelihood ratio test uses the raw counts; it does not use the
counts that DESeq2 replaced as outliers. It needs a design with an intercept,
and the workflow stops on a design with `0 +` or `- 1`. `contrast_detection:
0` turns off the whole detection step, this test included: every gene then
gets the Wald test.

A filter that keeps a gene when one of the two groups has enough detected
samples was considered and rejected, because it uses the group labels: among
all genes it keeps those whose counts happen to concentrate in one group, and
the test then runs on a selected set. The count above ignores the labels.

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

## Shrunken fold changes of zero

`log2FoldChange` holds the shrunken estimate and `log2FoldChange_unshrunk`
the fitted one. The test, its p-value and its adjusted p-value come from the
unshrunken fit, so a gene can pass the threshold and still have a shrunken
fold change of zero.

apeglm learns the width of its prior from all genes of the contrast. In a
contrast where almost no gene responds, that width becomes very small (0.008
to 0.026 in GSE228031, against 1 for apeglm's default prior), and an isolated
strong statistic can be shrunk to zero. In GSE228031 this happened to 4 of 13
genes at adjusted p < 0.05; with the default prior each kept 76% to 100% of
its estimate. The log of each contrast names the genes at the threshold whose
shrunken fold change is under a tenth of the unshrunken one. Read such a gene
as one that the data-adaptive prior does not support, and check it against
the shuffled labels below.

## Shuffled labels

`deseq2.label_shuffles: N` (or the same key inside one analysis) refits the
model N times for each contrast. Each refit permutes the labels of that
contrast's factor among the samples of its two groups. Every other sample
keeps its label, and every other column, including the covariates of the
design, stays with its sample. Shuffle i uses seed i, so a rerun gives the
same tables. Each refit applies the detection rule, both tests and the
analysis alpha, exactly as the real fit does.

Version 1.0.0 shuffled the labels among all samples of the analysis. That
shuffle moves samples between cohorts when the groups of a study were
processed at different times, and it mixes groups that carry a real effect
into every contrast. The shuffle within a contrast avoids both.

`results/{analysis}/deseq2/label_shuffle.tsv` holds one row per refit and
contrast: genes tested, genes at the adjusted p-value threshold, how many of
those carry the Cook's distance flag, and the share of p-values below 0.05.
`label_shuffle_summary.tsv` holds one row per contrast:

| Column | Content |
|---|---|
| `hits_real` | genes under the real labels |
| `shuffles` | refits that could be fitted |
| `shuffles_failed` | refits that could not be fitted |
| `shuffles_with_any_hit` | refits with at least one gene |
| `shuffles_with_at_least_real` | refits with at least as many genes as the real labels |
| `share_at_least_real` | (that number + 1) / (refits + 1); empty when no refit could be fitted |
| `arrangements` | the number of distinct ways to split the samples of the two groups |
| `median_hits_shuffled`, `max_hits_shuffled` | the middle and the largest shuffled count |

The HTML report of each contrast prints the summary.

How to read it. After a shuffle the two groups of the contrast do not differ,
so every gene the refit reports is a false one. A method that controls the
false discovery rate at 5% should then report any gene at all in at most
about 5% of refits. A dataset with strong unmodeled structure gives more,
because a shuffle that happens to align with that structure produces a long
list. `shuffles_with_any_hit` therefore measures how well the model is
calibrated on this dataset, and `share_at_least_real` shows whether the real
count stands above the dataset's own background. The rule does not change any
p-value.

Limits.

- The shuffle moves labels and leaves covariates in place, so it breaks any
  real association between the groups and a covariate. A permutation of
  residuals is not implemented.
- Two groups of 8 samples allow 12,870 distinct arrangements; N refits sample
  them with replacement. Use 100 or more refits.
- With small groups a shuffle often reproduces the real split or its mirror
  image: 2 of the 20 arrangements for 3 against 3. The share then cannot fall
  below about 2 / `arrangements`, however many refits run, and the rule says
  little for such a study.
- With N refits, the smallest share the summary can show is 1 in N + 1.
- A shuffle that makes the design matrix rank-deficient is recorded with its
  error message and left out of the summary.
- The workflow stops when `label_shuffles` is set for a design that holds the
  subject term, because shuffling within subjects is not implemented.
- The cost is N refits per contrast.


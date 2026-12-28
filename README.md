# snakemake-sra-rnaseq

A Snakemake workflow that takes a public Sequence Read Archive (SRA) study from accession to differential expression, enrichment, co-expression modules and an HTML report, and that checks its own results for the problems that most often make a bulk RNA-seq gene list wrong.

**Example reports** from the 101-library case study, as the workflow wrote them: https://masondandrus.github.io/snakemake-sra-rnaseq/

What it checks, beyond running the tools:

- **The configuration and the sample sheet, before any job runs.** Both are validated against schemas. A misspelled setting stops the run with its name in the message, where it would otherwise be ignored and the default used.
- **The design, before any job runs.** A model that would treat two samples of one animal as independent stops the workflow, as does a contrast level with no samples, a design term that does not exist, or a column of numbers in the design that the configuration has not declared as categorical or continuous.
- **Technical and tissue structure.** Each analysis regresses its leading principal components on every sample-sheet column, every library metric, and every marker-gene panel the configuration declares, so a batch or a dissection difference is named instead of left for the reader to find.
- **Genes the Wald test cannot handle.** A gene present in too few samples of a contrast is left out of that contrast's test and keeps its row with the reason. A gene absent from every sample of one group gets a likelihood ratio test, because the Wald statistic fails for such a gene, and its p-value is never smaller than the exact p-value of its detection counts.
- **Results that rest on one library.** Each results table gives Cook's distance per contrast and the largest share of a gene's counts held by one library, and flags a gene above DESeq2's threshold.
- **The dataset's own background.** On request the workflow refits each model with the labels of a contrast's two groups shuffled, and reports how many genes those refits give, so a short gene list can be compared with what chance produces in the same data.
- **Co-expression without the covariates.** The network is built after the design's covariates are removed from the expression values, so modules do not rebuild a batch or a tissue signal.
- **Every gene accounted for.** Results tables hold every modeled gene, the test it got, and a status for each missing adjusted p-value.

On a published 101-library study the component screen found a choroid plexus signal: with a marker score for that tissue in the model, 83 of the 84 genes of one contrast no longer pass the threshold ([case study](#case-study-heroin-self-administration-in-two-brain-regions-gse228031)).

```
SRA accession
   ↓  prefetch + fasterq-dump
FASTQ
   ↓  fastp (adapter/quality trimming) → FastQC
trimmed FASTQ
   ↓  salmon (selective alignment, decoy-aware index)
transcript quantifications
   ↓  tximport (lengthScaledTPM)
gene count matrix
   ↓  DESeq2 (+ apeglm LFC shrinkage)
results tables, MA plots, PCA, MultiQC report
   ↓  fgsea, WGCNA
enrichment tables, co-expression modules, HTML report
```

Three parts of the repository are [experimental](#experimental): a table that joins differential expression with eQTL and GWAS gene lists, a sample-sheet query for BigQuery, and label curation with a language model.

## Quickstart

```bash
git clone https://github.com/masondandrus/snakemake-sra-rnaseq
cd snakemake-sra-rnaseq

# 1. Build the sample sheet from SRA metadata in BigQuery
python workflow/scripts/fetch_sra_metadata.py --study SRP123456 --audit
python workflow/scripts/fetch_sra_metadata.py --study SRP123456 --out config/samples.tsv

# 2. Point config/config.yaml at the right reference and set your contrasts

# 3. Check the plan, then run
snakemake -n
snakemake --use-conda --cores 16
```

Shared outputs land in `results/qc/` (`multiqc_report.html`, `library_metrics.tsv`) and `results/salmon/`. Each analysis writes under `results/<analysis>/`: `counts/gene_counts.tsv`, `deseq2/*.results.tsv`, `deseq2/pc_associations.tsv`, enrichment tables, and one HTML report per contrast. A configuration without an `analyses` block has one analysis, `main`.

## Building the sample sheet from GEO

`workflow/scripts/geo_sample_sheet.py` builds a sample sheet from two public
files, a GEO series matrix and an SRA run table. Every `key: value` sample
characteristic becomes a column, and the script assigns no label itself. It
needs no Google Cloud project and no API key. `docs/studies/GSE228031.md` shows
the command for a 305-sample study. The sheet has one row per run. The runs of
one GEO sample share a sample name, and the workflow merges them when it
imports counts.

## More than one analysis from one study

A study often holds samples that one model must not mix: two tissues from the
same animals, two cohorts, two time courses. The `analyses` block gives each
subset its own design and contrasts, while download, trimming and
quantification run once:

```yaml
subject_column: "mouse_id"

analyses:
  BLA:
    subset: {brain_region: "BLA"}
  NAc:
    subset: {brain_region: "NAc"}
    design: "~ batch + group"
  all_libraries:
    contrasts: {}            # counts and diagnostics, no model
    pca_group: "brain_region"
```

With `subject_column` set, the workflow stops before any job runs when an
analysis with contrasts holds two samples of one subject and its design has no
term for that column. Each analysis also screens its first five principal
components against every sample-sheet column and every library metric (mapping
rate, decoy fraction, duplication, insert size, ribosomal and mitochondrial
share). [docs/analyses.md](docs/analyses.md) has the details.

## Design decisions

**Selective alignment with a decoy-aware index.** Salmon's decoy-aware selective alignment reduces spurious mappings from unannotated genomic sequence, which otherwise inflate abundance for a subset of transcripts (Srivastava et al., 2020). The cost is a genome-sized index build; the benefit is quantification that holds up on experimental rather than simulated data.

**`countsFromAbundance = "lengthScaledTPM"`.** Corrects for differences in average transcript length across samples while producing values on a count scale, so DESeq2's negative binomial assumptions still hold. The alternative, the original counts with an offset for transcript length, is what tximport passes to DESeq2 by default and is equally valid. This workflow uses length-scaled counts because the exported count matrix then carries the correction by itself: the label-shuffle refits, the marker scores and the co-expression network all start from that one matrix.

**prefetch before fasterq-dump.** Streaming `fasterq-dump` directly against NCBI is the usual cause of silently truncated FASTQ files on large studies. `prefetch` is resumable, and the rule carries `retries: 3`.

**Reference downloads resume.** The two GENCODE files come over one long `curl` transfer each. When a transfer breaks off or stalls, the rule continues from the bytes that arrived, up to 20 times, and tests the finished file with `gzip -t`. A test runs the rule against a local server that cuts every transfer.

**Layout-aware rule pairs rather than a checkpoint.** Paired- and single-end runs are handled by separate rules with distinct output patterns, so the DAG resolves statically from the sample sheet. Mixed-layout studies work without special handling.

**Intermediate FASTQs are `temp()`.** Raw and trimmed reads are deleted once consumed. A 40-sample study stays in the tens of GB rather than hundreds.

**Per-rule conda environments, with exact pins.** Each rule declares its own environment (`workflow/envs/`), so the salmon and R toolchains never have to co-resolve. Every environment file has a pin file for 64-bit Linux beside it (`<name>.linux-64.pin.txt`): the exact builds and checksums of every package in the environments that produced the GSE228031 results, 1,018 packages across eight environments. On 64-bit Linux Snakemake creates each environment from its pin file without solving. On other platforms it solves the environment file, which pins the main tools to a minor release. After a change to an environment file, `snakedeploy pin-conda-envs workflow/envs/<name>.yaml` writes a new pin file; a unit test fails while the two disagree. On 2026-12-08 Snakemake 9.27.1 built seven of the eight environments from their pin files on a workstation (its log says "Using pinnings from" for each); that run did not need the `qc` environment.

## Case study: heroin self-administration in two brain regions (GSE228031)

Browne et al. (2023) sequenced six brain regions from 51 male mice after heroin or saline self-administration. This workflow processed two of the regions, basolateral amygdala and nucleus accumbens: 101 paired-end libraries, from SRA download to reports, on one desktop. [docs/studies/GSE228031.md](docs/studies/GSE228031.md) has every number and the configuration; `analysis/GSE228031/` has the comparison script and its output.

| | |
|---|---|
| Libraries | 101 of 101 quantified; read-pair counts equal to the archive's in all 101 |
| Reads | 4.0 billion pairs in, 3.0 billion mapped; median salmon mapping rate 84.1% |
| Quantification | 608 jobs, 12 h 18 min on 32 threads, no failed job |
| Analyses | each region with a plain and an adjusted design, plus one descriptive analysis over all libraries |
| Label check | every library groups with its labeled region |

**A choroid plexus signal.** With the design `~ group`, 84 amygdala genes separate heroin from saline 24 hours after the last session. The component screen showed what they follow. The first principal component (30% of variance) follows a choroid plexus marker panel at r = 0.96, `Ttr` spans 18 to 16,920 transcripts per million across the 50 libraries, and the heroin group has the highest mean panel score. Of the 84 genes, 81% track the panel score.

The adjusted design holds three added terms, and the choroid plexus score is the one that removes the genes. Genes at adjusted p < 0.05 for this contrast, and what becomes of the 84 (`analysis/GSE228031/adjustment_terms.R`):

| Terms added to `~ group` | Genes | Of the 84, still below 0.05 | Log2 fold change of the 84 relative to `~ group`, median |
|---|---|---|---|
| none | 84 | 84 | 1.00 |
| choroid plexus score | 1 | 1 (`Xlr3a`) | 0.40 |
| striatal score | 204 | 83 | 1.02 |
| share of reads kept by trimming | 74 | 70 | 1.00 |
| all three | 0 | 0 | 0.34 |

With the choroid plexus score in the model, 83 of the 84 keep their direction and 50 keep a nominal p-value below 0.05, so the score accounts for most of the typical effect and not for all of it. Olney et al. (2022) describe choroid plexus contamination of brain dissections and recommend modeling the marker genes.

**Genes the Wald test cannot handle.** In the first results, 19 of 120 gene-contrast pairs at adjusted p < 0.05 had zero counts in every sample of one group and counts in one to four samples of the other, with log2 fold changes of 19 to 44. DESeq2 1.42.0 reproduces this on simulated counts. The detection rule now leaves a gene with too few detected samples out of the test, and a gene at zero in one whole group gets a likelihood ratio test: one such gene has a Wald p-value of 7e-32 and a likelihood ratio p-value of 0.037. Without these rules, models with labels shuffled over all six groups gave genes at adjusted p < 0.05 in 156 of 160 contrasts; with the rules of version 1.0.0, in 48 of 160.

**What remains.** Genes at adjusted p < 0.05:

| Contrast | Amygdala, `~ group` | Amygdala, adjusted | Accumbens, `~ group` | Accumbens, adjusted |
|---|---|---|---|---|
| Heroin vs. saline, 24 h | 84 | 0 | 5 | 5 |
| Saline history, heroin challenge | 0 | 0 | 0 | 0 |
| Heroin history, saline challenge | 1 | 3 | 0 | 0 |
| Heroin history, heroin challenge | 0 | 1 | 4 | 4 |

The last three contrasts are measured 30 days after self-administration, against mice with a saline history and a saline challenge. In the adjusted models, 3.8% to 6.6% of p-values fall below 0.05 in each contrast.

**No single gene is a finding.** Version 1.1.0 refits each model 100 times per contrast with the labels of the two groups shuffled. A shuffle removes any link between label and treatment, so a method that holds its 5% error rate reports a gene in at most about 5% of refits. These models report one in 18% to 67% of refits, and single refits return hundreds of genes. In the amygdala model `~ group`, the long lists come from shuffles that split the libraries by choroid plexus score: the four shuffles that put a score difference between the groups at least as large as the real one, in either direction, gave 398, 286, 23 and 5 genes, and no other shuffle gave more than 9. The long lists of the adjusted models do not follow the score, and nothing here explains them yet. No contrast of the adjusted models stands above that background at 0.05. The accumbens contrast of heroin against saline at 24 hours comes closest: its 5 genes survive the removal of a library and the recoding of a technical covariate, and 5 of 100 shuffled refits give five or more genes (share 0.059). Of the 13 adjusted hits, two rest on a single library each (the `cooks_outlier` column flags both), two sit at adjusted p = 0.0497, and four get a shrunken fold change of zero, because apeglm learns a very narrow prior from a contrast in which almost no gene responds. The 84 amygdala genes of the model `~ group` do stand above the background (2 of 100 refits, share 0.030), and they follow the choroid plexus score. The study notes hold each check.

**Tissue sampling or drug effect.** `Ttr` spans 18 to 7,929 transcripts per million in the 15 amygdala libraries from the two saline groups, so libraries of this region differ in choroid plexus content with no drug given. In the heroin group, 5 of the 11 libraries lie above 6,000 and the other 6 lie below 830, inside the range of the saline group at 24 hours. The panel score is higher in the heroin group by 1.06 (the score is standardized across the 50 libraries). Of the 31,824 ways to split these 18 libraries into groups of 11 and 7, 3.1% give a difference at least that large in the same direction, and 7.4% in either direction. A difference in how much choroid plexus the punches took in fits these numbers, and so does a drug effect on that tissue. These data cannot separate the two.

**Against the deposited tables.** The authors deposited full DESeq2 output and called genes at nominal p < 0.05 with a fold change beyond 30%, as their paper states. The rule has two readings: an absolute log2 fold change above log2(1.3), which the comparison uses, or a fold change above 1.3 or below 0.7. Both call the same genes that go up, and with them the deposited tables give the two overlaps that the paper states: 72 genes up in both the amygdala and the ventral hippocampus at 24 hours, and the same four genes up in five of the six regions. The second reading calls fewer genes that go down: 812 genes in place of 834 for the amygdala contrast, and 2,666 in place of 2,983 over the eight contrasts of these two regions (`fold_rule_two_readings.tsv`). The two pipelines agree on direction for 90% to 98% of those genes, and their Wald statistics correlate 0.59 to 0.79. The authors' own adjusted p-values keep 40 of their 2,983 gene-contrast pairs in these two regions, and 32 of the 40 are in the amygdala contrast above. The choroid plexus signal is in their own expression table: their panel score correlates 0.996 with this workflow's, mouse by mouse, and 76% of their 834 genes for that contrast track it. The nucleus accumbens serves as a negative control: none of their 318 genes for the same contrast tracks the score. In their tables for the other five regions, no marker gene of the panel is higher in the heroin group at p < 0.05; in the amygdala all nine are, by 6- to 10-fold. The paper's main text does not mention the choroid plexus. It reports that this amygdala contrast gives more genes than any other region, that the regulation is mostly upward, and that the genes are non-neuronal and enriched for extracellular-matrix processes. A larger share of choroid plexus tissue in those dissections would produce the same observations; the data cannot separate that from a drug effect on the choroid plexus.

Limits of the case study: two of six regions; the adjustment terms were chosen after looking at the data, which is why both designs are reported; the three terms entered the adjusted design together, and the table that separates them was computed afterwards; the shuffle background of the adjusted models is unexplained; gene-set results were not examined for the same confounds.

## Small study, end to end (GSE42805)

The workflow was first run from raw SRA downloads on GSE42805 ([Feng et al. 2014](https://pubmed.ncbi.nlm.nih.gov/24758366/); chronic cocaine vs. saline, mouse nucleus accumbens, 3 vs. 3, single-end) on a laptop in July 2026, on a clean desktop install in November 2026, and on the same desktop with the code of version 1.1.0 in December 2026 (Snakemake 9.27.1, WSL2 Ubuntu).

| | November 2026 | December 2026, version 1.1.0 |
|---|---|---|
| Salmon mapping rate | 81.4% to 85.4% | 81.4% to 85.4% |
| Genes in the model | 24,295 | 24,295 |
| Genes at adjusted p < 0.05 | 26 | 23, of which 22 are among the 26 |
| Gene sets at adjusted p < 0.05 | 64 (7 Hallmark, 57 GO biological process) | 69 (1 Hallmark, 68 GO biological process), of which 57 are among the 64 |
| Differentially expressed genes with a human eQTL | 8 of the 18 evaluable genes | 8 of the 18 evaluable genes; 8.2 expected by chance (odds ratio 0.96, p = 0.62) |

The laptop run gave 27 genes at adjusted p < 0.05.

- **It is a test that the workflow runs end to end.** The contrast is weak: the samples do not separate by condition, and few genes pass the threshold.
- **Two runs on the same reads do not give the same gene list.** The two runs trimmed the reads identically and mapped the same number of fragments in every library, and salmon still divided the fragments differently among similar transcripts. That moved one gene (`Acaa2`) out of the list, one (`Xpa`) into it, and one (`Gm21992`) from an adjusted p-value of 0.045 to 0.055. A rule added after the November run removed two more, which have zero counts in every saline library. [docs/studies/GSE42805.md](docs/studies/GSE42805.md) has the comparison.
- **The enrichment count depends on the ranking and on the run.** An earlier ranking, the sign of the fold change times -log10(p), gave 14 sets. The Wald statistic gave 64 and 69 in the two runs, led by energy metabolism terms. Neither list is interpreted at this sample size.
- **The convergence table is uninformative here,** and the overlap test says so: 8 shared genes against 8.2 expected.
- **The co-expression step did not run on six samples.** It ran for the first time on GSE228031 (50 and 51 samples, 11 and 13 modules).

The clean install found five defects that the development machine had hidden: an `r-wgcna` version pin that no longer resolved, the retirement of GWAS Catalog REST API v1, two wrong trait identifiers in the default configuration, a null-default operator missing in R 4.3, and a report rule that silently dropped the enrichment plot.

## Experimental

The three parts below run and have unit tests. None has been checked on real data to the standard of the rest of the workflow, and none is needed for the results above.

| Part | What is missing |
|---|---|
| Multi-evidence convergence | The eQTL and GWAS axes have no background gene set, so the overlap test treats every gene as equally likely to be on them. Both read live services. The two real runs (GSE42805) each gave 8 shared genes against 8.2 expected. |
| Sample sheet from BigQuery | Needs a Google Cloud project. Not run since the first version of the workflow. |
| Label curation with a language model | Tested with a stand-in for the model. Never used on a real study. |

### Multi-evidence convergence

A DESeq2 result gives you a ranked list and nowhere obvious to start. The
optional annotation module narrows it by asking which genes are named by more
than one kind of evidence: differential expression, hub status in a
co-expression module associated with the contrast, a cis-eQTL in the matched
tissue, and mapping to a GWAS variant for a relevant trait. Module association
is fitted on the module eigengenes with the DESeq2 design formula and the same
numerator and denominator as the contrast, and corrected across modules.

The axes are declared in config rather than hardcoded, and normalised to a
common contract, so a fifth line of evidence — differential ATAC peaks, CUT&RUN
targets, a druggable-genome list — is a config entry rather than a code change.
The same type can appear more than once; two brain regions is two eQTL axes.

Output is one row per gene with an `evidence` string (`DEG|eQTL|GWAS`), the
supporting statistic from each axis, and an UpSet plot of the intersections.
A gene with several orthologs can reach one axis through more than one of
them; the table shows the strongest row and counts the others, and a second
table lists every match.

eQTLs come from GTEx by default; RatGTEx is a one-line switch and covers the
regions the addiction literature actually uses (NAcc, IL, PL, OFC, LHb, pVTA,
RMTg, BLA). GWAS comes from the NHGRI-EBI Catalog. Both are cached under
`resources/annotation/` with a provenance record of source URL, retrieval date,
and thresholds.

Two things the module is careful about. WGCNA is unreliable below roughly 15
samples, so under `annotation.wgcna.min_samples` the rule writes an empty hub
table and records why, and convergence reports how many axes it actually had —
a missing axis is honest, a fabricated one is not. And the evidence count is a
prioritisation heuristic, not a statistic: the axes are correlated, and eQTL
and GWAS naming the same gene is shared gene identity, not colocalisation.

Details and configuration in [docs/convergence.md](docs/convergence.md).

### Building the sample sheet with SQL

The SRA's metadata is queryable in BigQuery (`nih-sra-datastore.sra.metadata`), so run accessions, library layout, and submitter sample attributes can be pulled with a query instead of clicked out of the Run Selector. `resources/sra_metadata.sql` does this and normalises the result into the four columns the workflow requires: `run`, `sample`, `condition`, `library_layout`.

The catch worth knowing: sample attributes are submitter-defined key/value pairs, not fixed columns, so `treatment_sam` in one study is `condition_sam` or `genotype_sam` in the next. Run the audit query first — it lists every attribute key a study actually used, with example values — then edit the `COALESCE` block to match. Guessing here is how sample sheets end up quietly mislabelled, which is the kind of error that survives all the way to a volcano plot.

```bash
python workflow/scripts/fetch_sra_metadata.py --study SRP123456 --audit
```

### LLM-assisted sample sheet curation

`workflow/scripts/curate_samples.py` uses the Claude API to propose `condition`
assignments from submitter free text — the cases the SQL `COALESCE` block cannot
reach, like a design written as "5 mg/kg cocaine, 24h withdrawal" inside
`source_name_sam`.

**It is deliberately not a Snakemake rule.** Model output is non-deterministic;
a model call inside the DAG would mean the same accession could yield different
counts on different days, which destroys the property this repo exists to
demonstrate. The script writes a proposal and a provenance record, you review
and accept, and the committed `samples.tsv` is what the pipeline reads. Every
number downstream traces to a reviewed, version-controlled artifact.

```bash
export ANTHROPIC_API_KEY=sk-ant-...   # https://platform.claude.com

python workflow/scripts/fetch_sra_metadata.py \
    --study SRP123456 --dump-attributes resources/SRP123456.attributes.json

python workflow/scripts/curate_samples.py \
    --attributes resources/SRP123456.attributes.json          # one model call; writes a proposal
python workflow/scripts/curate_samples.py \
    --attributes resources/SRP123456.attributes.json \
    --accept --out config/samples.curated.tsv                 # no model call; writes a new sheet
```

`--accept` reads the saved proposal file. It never contacts the model, so the
labels that reach the sample sheet are the labels that were reviewed. It stops
if the attributes changed after the proposal, if any run is still `UNRESOLVED`,
or if `--out` already exists, and it leaves the input sample sheet untouched.
To overrule a label, edit its `condition` in the proposal and set its
`confidence` to `manual`; the acceptance record notes that the proposal was
edited.

The model is treated as untrusted input, not an authority. Responses are
rejected if they invent runs, drop runs, duplicate runs, or assign a condition
without quoting the attribute text it came from. The quote must sit in the
attribute that the response names, and it must not also occur under that
attribute in a run given a different label. These checks cannot catch two
labels that are swapped, which is why a person reviews the proposal. Anything the model cannot
support is returned as `UNRESOLVED` for you to resolve by hand rather than
guessed. Runs below high confidence are flagged in the report. Candidate
covariates — batch, sex, collection date — are surfaced as suggestions for
`deseq2.design`; the script never edits the design itself.

Each run writes `*.curation_provenance.json` recording the model, temperature,
prompt hash, input hash, token usage, and the raw response. Commit it next to
the sample sheet.

Cost is a few cents per study at current API rates.

## Limits

- The pin files cover 64-bit Linux only.
- The reference is fixed to GENCODE release M39 by its addresses. The gene sets come from the `msigdbr` package, pinned at 25.1.1, and the enrichment log records the MSigDB release that the package reports; `enrichment.gene_sets_file` replaces the package with a file that the study keeps. The eQTL axis reads a live service: its provenance file records the release that the service reports, but the workflow cannot request a specific release. The axis filters on the table's q-value column and stops when a table holds p-values only, until the axis entry says how to filter it. The column layout of the RatGTEx table has not been checked against the live file, so a RatGTEx axis may need that setting.
- The workflow tests run 25 of the 31 rules. Two sets of tests start at synthetic salmon output and end at the convergence table. The read-level test starts at simulated reads and runs trimming, FastQC, MultiQC, the decoy-aware salmon index, quantification, `apeglm` shrinkage, enrichment from a gene-set file and the report. No test runs `prefetch`, `fasterq-dump`, the ortholog lookup, the eQTL axis or the GWAS axis, and no test calls `msigdbr`; a dry run checks the wiring of those rules.
- The read-level test uses a reference of 100 genes with random sequences and libraries of 2,200 to 3,700 fragments. It does not test multi-mapping between related genes, adapter removal, a full-size index or the memory that one needs. salmon settles a library type after 50,000 mappings, so libraries of this size do not test the detection behind `--libType A`.
- The workflow merges several runs of one sample at import. The test of that step uses synthetic runs in which every transcript has the same effective length. No real study with several runs per sample has run through the workflow.
- GSE42805 ran from the archive to the report on 2026-12-28 with the code of version 1.1.0 (commit `864e0c9`). Both GENCODE transfers of that run broke off and were completed outside the workflow; the download rules resume a broken transfer since then. For GSE228031 every step after quantification ran again on the same day at the same commit, on the quantification of 2026-11-30. Its reads were not quantified a second time.
- salmon's estimates differ slightly between two runs on the same reads, and a gene whose reads fit several transcripts can change enough to enter or leave a gene list. The workflow does not measure this uncertainty. It was observed on GSE42805 and has not been measured on GSE228031. [docs/analyses.md](docs/analyses.md#differences-between-two-runs) says what to do about it.
- The detection threshold, the marker panels and the adjusted designs were chosen on GSE228031. No held-out dataset has tested them.
- Interaction contrasts, matched-null tests for the convergence table, and a DESeq2 against edgeR comparison are not implemented.
- DESeq2 does not replace outlier counts when a design holds a continuous covariate. The results table flags a gene whose Cook's distance exceeds DESeq2's threshold in one sample (`cooks_outlier`); the workflow does not remove it.

## Repository layout

```
config/
  config.yaml            reference URLs, tool parameters, design, contrasts
  samples.tsv            one row per SRA run
workflow/
  Snakefile              targets
  schemas/               the allowed configuration keys and sample-sheet columns
  lib/analyses.py        resolves and checks the analyses a configuration declares
  rules/                 download, qc, quant, de
  envs/                  conda environments, one per toolchain, each with a pin file for 64-bit Linux
  scripts/               one script per rule; lib/ holds the functions that the unit tests cover
                         geo_sample_sheet.py builds a sample sheet
                         fetch_sra_metadata.py, curate_samples.py (experimental)
resources/
  sra_metadata.sql       BigQuery sample-sheet query + attribute audit query
.github/workflows/ci.yml unit tests, validation tests, lint and dry run under Snakemake 8 and 9;
                         R tests and workflow tests in the workflow's conda environments
```

## Configuration

| Key | Purpose |
| --- | --- |
| `reference.transcriptome_url` / `genome_url` | GENCODE FASTAs. Swap both together — the decoy index needs a matching genome build. |
| `salmon.kmer` | 31 by default; drop to 23–25 for reads under ~50 bp. |
| `salmon.libtype` | `A` infers strandedness; verify against `lib_format_counts.json`. |
| `deseq2.design` | A DESeq2 formula with an intercept, over columns of the sample sheet, library metrics and marker panels. Required. |
| `deseq2.min_count` / `min_samples` | Pre-filtering threshold, independent of the design. Required, as are `deseq2.alpha`, `deseq2.lfc_shrink` and `enrichment.species`. |
| `contrasts` | `[factor, numerator, denominator]` per contrast; the key becomes the output filename. |
| `analyses` | Optional. Named subsets of the sample sheet, each with its own design and contrasts. Settings an entry leaves out come from `deseq2` and `contrasts`. |
| `subject_column` | Optional. Column that identifies the animal or donor; guards against a model over repeated subjects. |
| `marker_panels` | Optional. Gene-symbol lists that mark a tissue or cell type. Each analysis scores its samples on each panel; a design may name a panel. |
| `deseq2.contrast_detection` | Fraction of the smaller group's size that must reach `min_count`, counted over both groups of a contrast, for a gene to enter that contrast's test. Default 0.75. |
| `deseq2.label_shuffles` | Number of refits with shuffled labels per contrast. Default 0; use 100 or more. |
| `deseq2.numeric_columns` | `{column: categorical}` or `{column: continuous}` for a sample-sheet column of numbers that a design holds and no contrast uses. The workflow stops without it. |
| `annotation.wgcna.remove_covariates` | Remove design terms that no contrast uses before the network is built. Default true. |
| `enrichment.min_size` / `max_size` | Smallest and largest gene set that enters the enrichment test, counted over the ranked genes. Defaults 15 and 500. |
| `enrichment.gene_sets_file` | Optional. File of gene sets that the enrichment reads in place of `msigdbr`. |

The workflow validates this file against `workflow/schemas/config.schema.yaml`, and each row of the sample sheet against `workflow/schemas/samples.schema.yaml`, before it plans a job. The sample sheet needs the columns `run`, `sample` and `library_layout`; every other column is free. A run that appears twice stops the workflow. Several runs may name one sample: the workflow quantifies each run and sums the counts per sample at import. A column that differs between the runs of one sample must stay out of designs, contrasts and subsets ([docs/analyses.md](docs/analyses.md#samples-with-several-runs)).

Without `enrichment.gene_sets_file`, the enrichment takes the Hallmark and Gene Ontology biological process collections from `msigdbr`. With it, `fgsea.R` reads the gene sets from the named file and does not load `msigdbr`. The file is a tab-separated table with the columns `collection`, `gene_set` and `gene_symbol`, one row per gene of a set, or a Gene Matrix Transposed (GMT) file, whose sets form one collection named after the file. A file under version control freezes the gene sets of a study, and the enrichment log records the checksum of the file. The schema still requires `enrichment.species`; the enrichment does not use it when the file is set.

Non-human studies need the transcriptome and genome URLs changed. `tx2gene.py` parses GENCODE-style pipe-delimited FASTA headers; an Ensembl FASTA needs a GTF-derived map instead.

## Running on a cluster

```bash
snakemake --use-conda --profile <your-profile> --jobs 100
```

Rules declare `threads` and `mem_mb`. The salmon index build is the memory ceiling at roughly 32 GB for a decoy-aware human index. Each download holds one unit of `sra_download` and each conversion one unit of `fastq_scratch`; `--resources sra_download=3 fastq_scratch=3` bounds the disk that waiting archives and uncompressed reads occupy. Download, conversion and salmon jobs write time and peak memory to `benchmarks/`.

## Testing

Continuous integration (CI) runs `snakemake --lint` and a full dry run in the `.test` working directory, a static check of the Python scripts, the Python unit tests, and the validation tests on every push, under Snakemake 8 and Snakemake 9. `.test` holds its own configuration, so the checks read nothing from `config/config.yaml`. Run the same checks locally:

```bash
snakemake --lint --directory .test
snakemake -n --directory .test
python -m pytest tests/unit tests/integration/test_validation.py
```

Two further layers need R with DESeq2, tximport and WGCNA. A second CI job runs both: the R unit tests in a test environment (`tests/environment.yaml`), and the workflow tests with `--use-conda`, so every tested rule runs in the conda environment that the workflow itself declares. Locally they use the R on the path:

```bash
Rscript tests/unit/run_r_tests.R .        # results table, enrichment ranking, gene-set file, module-trait model, component screen, merging of runs, ortholog chunks
python -m pytest tests/integration        # salmon output to convergence table on synthetic data, golden tables
```

The integration test simulates salmon output with known structure: one module driven by treatment, one driven by sex, one driven by neither, a gene with a p-value of zero, and a count outlier. It then checks that every modeled gene reaches the results table, and that the hub axis of each contrast holds genes from the module tied to that contrast and none from the others. A second fixture splits 5 of the 16 samples over two runs each, and the test requires the count table and the results tables of the unsplit fixture. Two tests cover reruns: a second invocation in a finished working folder must find nothing to do, and a changed gene list must rebuild its own axis and no other step. A unit test requires every rule to declare the helper files that its script loads, because Snakemake follows a rule's script and nothing that the script sources.

The simulated study (`tests/fixtures/sim_study`) holds a design that the first fixture lacks: 48 animals of two sexes and two treatments, with a bimodal score, six animals in each cell and three animals in each litter. Its 2,000 genes carry a treatment effect, a slope on the score, a slope that differs between the treatments, a sex effect, three latent factors and a tissue signature that eight treated libraries carry. One library is an outlier, and one gene is at zero in every control. `truth_genes.tsv` and `truth_samples.tsv` state every planted value. `tests/fixtures/sim_null` has the same shape and no effect of sex, treatment or score. `tests/integration/test_sim_study.py` runs the workflow on both. It requires that each contrast finds the sets that differ between its groups, that the tissue signature leaves the treatment list when its marker score is in the model, that each latent factor makes one module, and that the study without effects gives almost no genes. No contrast of the workflow can test the slope that differs between the treatments; the genes are there for a later version.

Golden tables (`tests/golden`) hold the results tables of the first fixture and of the read-level fixture. A test compares each new table with its golden copy, so a change that alters a result has to say so. salmon gives slightly different counts in every run, so the read-level comparison starts at a stored salmon output and has shrinkage off:

```bash
python tests/fixtures/sim_study/generate.py --out tests/fixtures/sim_study          # rewrite the simulated study
python tests/fixtures/sim_study/generate.py --null --out tests/fixtures/sim_null    # rewrite the study without effects
python tests/fixtures/sim_study/generate.py --workdir <directory>                   # a working directory for the workflow
PIPELINE_TEST_WRITE_GOLDEN=1 python -m pytest tests/integration/test_workflow.py tests/integration/test_golden.py    # rewrite the golden tables
```

The read-level test (`tests/integration/test_reads.py`) runs the workflow from reads to the report. Its fixture lives in `tests/reads/data` and takes 1.5 MB: a transcriptome of 100 genes and 125 transcripts with GENCODE-style headers, a genome of two contigs that serves as the salmon decoy, reads of 75 bases for six paired-end libraries and one single-end library, a sample sheet, a gene-set file and a table of the planted truth. Ten genes are four-fold up in the treated libraries and ten are four-fold down. `tests/fixtures/make_reads_fixture.py` writes the fixture from a fixed seed, and unit tests check that the script reproduces the committed files and that every read lies on the reference where the simulation put it.

The test copies the reads to `results/fastq/`, where `fasterq-dump` would have written them, and points the reference addresses at the committed FASTA files, so no rule reaches the network. It checks that 40 jobs of 19 rules run, that fastp keeps the reads, that salmon maps them as inward-facing mates from both strands and leaves the genomic fragments unmapped, that the gene counts follow the simulated fragment counts, that the planted genes have the smallest p-values and finite `apeglm` fold changes, that the enrichment reads the gene-set file and finds the two planted sets, and that the report holds its sections. The second CI job runs it with `--use-conda`. Locally it runs with `PIPELINE_TEST_USE_CONDA=1`, or with fastp, FastQC, MultiQC, salmon, pandoc and the R packages on the path; without them the run skips and only its dry-run check executes:

```bash
python tests/fixtures/make_reads_fixture.py --out <directory>            # rewrite the fixture
PIPELINE_TEST_USE_CONDA=1 python -m pytest tests/integration/test_reads.py
```

## References

Browne, C. J., Futamura, R., Minier-Toribio, A., Hicks, E. M., Ramakrishnan, A., Martínez-Rivera, F. J., Estill, M., Godino, A., Parise, E. M., Torres-Berrío, A., Cunningham, A. M., Hamilton, P. J., Walker, D. M., Huckins, L. M., Hurd, Y. L., Shen, L., & Nestler, E. J. (2023). Transcriptional signatures of heroin intake and relapse throughout the brain reward circuitry in male mice. *Science Advances, 9*(23), eadg8558. https://doi.org/10.1126/sciadv.adg8558

Olney, K. C., Todd, K. T., Pallegar, P. N., Jensen, T. D., Cadiz, M. P., Gibson, K. A., Barnett, J. H., de Ávila, C., Bouchal, S. M., Rabichow, B. E., Ding, Z., Wojtas, A. M., Wilson, M. A., & Fryer, J. D. (2022). Widespread choroid plexus contamination in sampling and profiling of brain tissue. *Molecular Psychiatry, 27*(3), 1839–1847. https://doi.org/10.1038/s41380-021-01416-3

Srivastava, A., Malik, L., Sarkar, H., Zakeri, M., Almodaresi, F., Soneson, C., Love, M. I., Kingsford, C., & Patro, R. (2020). Alignment and mapping methodology influence transcript abundance estimation. *Genome Biology, 21*(1), 239. https://doi.org/10.1186/s13059-020-02151-8

## License

MIT

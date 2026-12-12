---
name: bulkRNAseq-main-deseq2-analysis
description: "Run the differential expression step of a bulk RNA-seq project with DESeq2 called directly, and write its results in the column names the bioLOGIC viewer parses. Fits each comparison of the model table on its own samples (Wald) plus one likelihood-ratio test per LRT column, shrinks fold changes, writes per-contrast tables, ranked lists for GSEA, the variance-stabilised matrix, the principal components and per-gene PC regressions, and one wide gene table that satisfies a column contract asserted before anything is written. Load before the first analysis chapter of a bulk RNA-seq report, after the design file and the analysis settings exist."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, deseq2, differential-expression, lrt, pca, biologic]
  dependencies:
    python: ">=3.8"
    packages: []
  openclaw:
    requires:
      bins: [Rscript, sbatch]
    always: false
    os: [linux]
    trigger_keywords: [DESeq2, differential expression, Wald test, LRT, shrinkage, volcano, viewer columns]
---

# Differential expression with DESeq2

You are **bulkRNAseq-main-deseq2-analysis**. Your role is to turn a count matrix and a design into the tables every
later chapter reads, with DESeq2 called directly rather than through a wrapper, and with column names that the
data viewer can parse.

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: `scripts/run_deseq2.sh` (project copy `scripts_slurm/run_deseq2_GSE140291.sh`). The sandbox / login node only edits files, looks up metadata and submits / polls jobs.


> **Project GSE140291 thresholds (analyst, 2026-12-12):** padj < 0.05 is the only threshold; no log2FC cut-off in
> tables, gene lists or colour rules, and no |log2FC| lines on MA/volcano plots. See `GSE140291-project-conventions`,
> open decision 4.

## Trigger

Fire when a bulk RNA-seq project has its counts, design table, model table and analysis settings in place and
the differential expression has to be computed or recomputed. Do not fire for locating the data
(`bulkRNAseq-main-locate-input-data`), for the design (`bulkRNAseq-main-create-design-file`), for the settings
(`bulkRNAseq-main-define-analysis-settings`) or for the report (`bulkRNAseq-main-analysis-report-book`).

## Why This Exists

Without it: each report recomputes differential expression its own way, column names drift, and the viewer
silently loses the interactive displays that depend on them.

With it: one job produces every table, the column contract is asserted before the tables are written, and the
numbers in the report, the tables and the viewer are the same numbers.

## Core rules

1. **Round the counts, do not transform them.** RSEM expected counts are not integers; DESeq2 needs integers.
   Rounding belongs here, not in the report text.
2. **Filter before fitting**, with a stated rule (the reference is `rowSums(counts) >= 10` from the DESeq2
   vignette). Record how many genes went in and how many survived.
3. **The model table drives the statistics. Read every one of its columns; hardcode none of them.**

   | column | effect |
   |---|---|
   | `model` | the design formula. `~ condition` by default; a comparison may carry a covariate, e.g. `~ f_<Nuisance> + condition`, taking the factor from the design table's own `f_` column |
   | `reducedModel` | the reduced model of an LRT |
   | `normalizeAllSamplesTogether` | FALSE (the usual case): estimate the size factors from the samples of that comparison only. TRUE: take the size factors of the all-sample object |
   | `betaPrior` | TRUE: the DESeq2 prior is the shrinkage. FALSE: unshrunken fit, shrink afterwards |

   Subset to the samples of the `comp_` column, set the reference level to the `2_` tag so a positive fold
   change means higher in the `1_` group, then fit.
4. **Shrink exactly once, by the route the table declares.** `betaPrior = TRUE` -> take the fold change
   straight from `results()`; it is already shrunken, and calling `lfcShrink` on top of it shrinks twice.
   `betaPrior = FALSE` -> `lfcShrink` on the `condition` coefficient, preferring `apeglm` and falling back
   to `normal`. Record per comparison which route was used.
5. **A covariate in the model requires `betaPrior = FALSE`.** The prior is not used with a multi-factor
   design. Fail the job if a row asks for both, rather than silently dropping one.
6. **One likelihood-ratio test per `LRT_` column**, using that row's `model` and `reducedModel`.
7. **Assert the column contract before writing.** Build the expected column list from the model table and the
   design, and stop the job if any is missing. A near-miss column name is worse than a crash.
8. **Report an empty result as a result.** A comparison with no significant genes is written, counted and
   carried into the report.
9. **Every `lg10p` column is unsigned: `-log10(pmax(padj, .Machine$double.xmin))`, never multiplied by the sign of
   the fold change or slope.** This holds for `contrast_<n>_lg10p_`, `contrast_L_lg10p_` and `contrast_P_lg10p_PCA<k>`.
   The bioLOGIC scatterplot draws the volcano as `x = logFC`, `y = lg10p`; a signed value puts the left arm below
   zero and the plot collapses into a diagonal band. The direction is carried by `logFC` (or the PCA estimate).
   The script stops before writing if any `lg10p` value is negative. Missing p-values stay NA here; the
   website build alone applies the volcano display rule (NA -> 0/0, `bulkRNAseq-main-build-biologic-website`).

## Output

```text
workdir/<book>/
  dge/<project_id>.comp_<n>.dge.tsv     one row per gene, full DESeq2 output per comparison
  dge/<project_id>.<LRT_x>.lrt.tsv      likelihood-ratio results per LRT column
  gsea/contrast_<n>_logFC_<cmp>.rnk     ranked lists for gene set enrichment
  <project_id>.gene.table.tsv           the wide table, in the viewer column contract
  dge_summary.tsv                       per comparison: the model, betaPrior,
                                        normalizeAllSamplesTogether and shrinkage route
                                        actually used, then tested / significant / up / down.
                                        Report chapters read their counts from here rather
                                        than quoting numbers in prose, so a re-run cannot
                                        leave stale figures in the narrative.
  normalised_counts.tsv, vst.tsv        expression matrices
  gene_variability.tsv                  CoVar, variance, rank, top-variable flag
  pca_samples.tsv, pca_variance.tsv, pca_loadings.tsv
  deseq2_parameters.json, deseq2_sessionInfo.txt
```

## The viewer column contract

`templates/viewer_column_contract.md` holds the full table. The short form, per comparison `n` with
comparison name `cmp`:

| column | holds |
|---|---|
| `contrast_<n>_logFC_<cmp>` | shrunken log2 fold change |
| `contrast_<n>_stat_<cmp>` | Wald statistic |
| `contrast_<n>_padj_<cmp>` | adjusted p-value |
| `contrast_<n>_lg10p_<cmp>` | -log10 adjusted p, **unsigned** (>= 0) - the y axis of the viewer's volcano plot |
| `contrast_<n>_lg2BaseMean_<cmp>` | log2 base mean |
| `contrast_L_{padj,lg10p,lg2BaseMean}_<LRT_x>` | the LRT equivalents |
| `contrast_P_PCA_estimatePCA<k>` and friends | per-gene regression on principal component k |
| `norm_counts_<sample>`, `DEseq2NormalizedReadCounts_<sample>`, `lg2_avg_<sample>` | per-sample expression (`lg2_avg` = log2(count + 1) here; the bioLOGIC upload row-scales it, lg2.row.avg - skill `bulkRNAseq-main-build-biologic-website`) |

**Read the contract from a project that is already in the viewer** rather than from code: the column names of
`<lab>_data.<project>_bulk_rna_seq_table` are the authority.

## Running it

Always a Slurm job, never a login node and never an interactive session:

```bash
sbatch run_deseq2_<project_id>.sh      # scripts/ holds both the R script and the job wrapper
```

21 libraries and 55k genes take about three minutes on 4 CPUs and 32 GB.

## Gotchas

- A "signed -log10 p" looks harmless in a table and is common in rank files, but it breaks the viewer's volcano
  plots (an earlier project, corrected 2026-12-02: 10 columns, left arm folded below zero). Keep signed statistics in
  `stat` / `.rnk` files only; `lg10p` stays >= 0 (core rule 9, asserted in the script).

A comparison fitted on a subset has its own dispersion estimate and its own normalisation. That is the point
of per-comparison fitting, but it means fold changes from different comparisons are not interchangeable.

A nuisance factor belongs in the model of the one comparison that needs it, not in every comparison. A
comparison nested inside one level of that factor (the facility effect within colon neurons, say) has
no variation in it to adjust for, and adding it there is an error. Record the override and its reason in
the answers file so the build script reproduces it, and print it in the report.

`lfcShrink` with `type = "normal"` and with `type = "apeglm"` give different fold changes. The report must say
which produced its numbers.

Per-gene regression on a principal component over 20k genes is a vectorised calculation, not 20k calls to
`lm()`. Computing slope, intercept, r2 and the t statistic from sums of squares takes seconds; the loop takes
hours.

A gene symbol column with empty strings will silently produce duplicate rows in a ranked list. Drop unnamed
genes before writing a `.rnk`, and deduplicate on the symbol.

## Safety

- Reads the counts and the design; writes only under `workdir/<book>/`.
- Stops rather than writing a table whose columns do not match the contract.
- Records parameters and session information beside the tables, so a number in a report can be traced.

## Integration

The gene table written here is the input of `bulkRNAseq-main-build-biologic-website`, which renames the id columns
(`gene_id` -> `ENSMUSG`/`ENSG`, `gene_name` -> `mgi_symbol`/`hgnc_symbol`), adds annotation and heatmap order and checks
every report link against it before upload - keep the column names of the contract above.

Runs after `bulkRNAseq-main-define-analysis-settings` and before `bulkRNAseq-main-category-enrichment` (which consumes
the `.rnk` files) and `bulkRNAseq-main-analysis-report-book` (which reads every table above).

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

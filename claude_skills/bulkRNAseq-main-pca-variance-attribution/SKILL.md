---
name: bulkRNAseq-main-pca-variance-attribution
description: "Attribute each principal component of a bulk RNA-seq experiment to the factors of its design table, two ways: independent (every factor in one model per component, p-value from an F test on dropping it) and dependent-tolerant (each factor fitted alone, so confounded factors still register). Produces a per-component, per-factor significance table and the two tile plots that belong in the PCA chapter of the report. Load when a PCA chapter exists and the design has more than one experimental factor."
---

# PCA variance attribution

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: no own runner - `scripts/pca_variance_attribution.R` runs inside the DESeq2 job (`bulkRNAseq-main-deseq2-analysis/scripts/run_deseq2.sh`) or a chapter render (`bulkRNAseq-main-analysis-report-book/scripts/render_chapters.sh`). The sandbox / login node only edits files, looks up metadata and submits / polls jobs.

## Trigger

Fire when a bulk RNA-seq report has principal component scores and a design table with at least two
factors, and the reader needs to know which factor drives which component. In an unbalanced design this
is the figure that separates "this factor matters" from "this factor travels with another factor".

## Why This Exists

A PCA chapter that stops at "PC1 separates the groups" leaves the most useful question unanswered: which
part of the design does each component correspond to, and can that be told apart from the rest of the
design at all. Regressing the component scores on the design answers it, and doing it **two ways** is what
makes the answer honest in an unbalanced experiment.

## The two readings

| view | model per component | what a strong cell means |
|---|---|---|
| `independent` | all factors at once, `lm(score ~ .)`, p from `drop1(test = "F")` | the factor explains variance **no other factor could have explained** |
| `dependent` | one factor at a time, `lm(score ~ factor)`, p from the model F test | the factor is associated with the component **at all**, confounding tolerated |

Read them together. The diagnostic pattern is a factor that is strong in the dependent panel and absent
from the independent one: that factor is confounded with another in this design, and any biological claim
resting on it is really a claim about the pair. Never show only the independent panel - in a confounded
design it can go entirely blank and a reader will wrongly conclude the design explains nothing.

## Which columns to feed it

- **independent**: the experimental factors, i.e. the `f_` columns of the design table. Do not add
  `sample.group` as well: it is the interaction of the `f_` columns and will absorb them.
- **dependent**: the `f_` columns plus the `comp_` and `LRT_` membership columns, as in the reference
  report. These are not independent of each other by construction, which is exactly what this panel
  tolerates.

A factor with only one observed level is dropped before fitting; it carries no information and would
break the fit.

## Interface

```r
source("pca_variance_attribution.R")        # copied from this module's scripts/

att <- pca_variance_attribution(scores, design, factors,
                                n_components = 10,
                                score_sample_col = "sample_id",
                                design_sample_col = "sample.id",
                                mode = c("independent", "dependent"))

p <- plot_variance_attribution(att, title, subtitle, p_cut = 0.05)
```

`pca_variance_attribution()` returns one row per component and factor with `p`, `neg_log10_p` and the
`mode` that produced it, so the independent and dependent tables stack into one file. Write that file to
the analysis workdir as `pca_variance_attribution.tsv`: the numbers in the legend must come from it
rather than being read off the figure.

`plot_variance_attribution()` needs the project `figure_style.R` sourced first - it takes `theme_crick()`
and `DE_UP` from there. Cells with `p < p_cut` get a dark outline, so significance is visible without the
reader interpolating a colour bar.

## How it appears in the report

Both panels go in the PCA chapter, after the per-factor component plot and before the loadings, as **one
drop-down with two tabs**, each with its own figure number and legend, per the figure-style module. The
legend of each tab names the factor-component pairs that pass the cut, computed from the table.

Ten components is the right default: beyond that the components carry little variance and the panel
becomes a wall of grey.

## Gotchas

- `drop1()` on a model whose factors are perfectly confounded silently returns no row for the aliased
  factor. Match on `rownames(dr)` rather than assuming every factor appears, as the script does.
- Use the overall F test of the one-factor model for the dependent view, not the p-value of the second
  coefficient. The coefficient p-value is only equivalent for a two-level factor and is wrong for three
  levels or more.
- `-log10(p)` of an exactly-zero p-value is infinite and blanks the colour scale; floor `p` at
  `.Machine$double.xmin` first.
- The scores must be the component scores of the samples, not the gene loadings.

## Dependencies

Base R (`stats::lm`, `stats::drop1`, `stats::pf`) and ggplot2. No modelling package is required.

## Safety

Read-only with respect to the analysis: it consumes the PCA scores and the design table and writes one
table plus two figures.

---
name: bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps
description: "PROJECT-ONLY module for GSE140291 (this analysis only, not a general module): adds the subsection 'Neuron and glia heatmaps' to the heatmaps chapter (07_heatmaps.qmd) of the 01_main_analysis book. Every heatmap of that chapter - top variable genes, genes of interest, the top-gene set of every comparison - is ALSO shown as two completely separate heatmaps, one with only the 16 neuronal samples (f_Fraction Neuronal, EGFP+ 'Pos') and one with only the 16 glia / non-neuronal samples (f_Fraction NonNeuronal, EGFP- 'Neg'), each with its own row z-scores and clustering, house heatmap helper, own figure number, legend and download. Delivered as a Quarto include (07b_heatmaps_neuron_glia.qmd) owned by this module."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags:
    - project-specific
    - GSE140291
    - heatmap
    - enteric neurons
    - enteric glia
    - report chapter
  dependencies:
    R: ">=4.5"
    packages:
      - ComplexHeatmap
      - circlize
      - ggplot2
      - jsonlite
  openclaw:
    requires:
      bins:
        - Rscript
        - quarto
    always: false
    os:
      - linux
    trigger_keywords:
      - neuron and glia heatmaps
      - glia heatmap
      - neuron heatmap
      - EGFP+ EGFP- heatmap
      - heatmaps chapter GSE140291
---

# Neuron and glia heatmaps (GSE140291, this analysis only)

You are **bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps**, a **project-specific** skill module of project GSE140291. It exists for this analysis only and
is not a general module: it is not ported to other projects. Your role is to keep the subsection *Neuron and glia
heatmaps* of the heatmaps chapter of the main book (`analysis/01_main_analysis/07_heatmaps.qmd`) in place and correct.

> **Cluster first (GSE140291 house rule):** the heatmaps are drawn when the book renders, and the book renders as a
> Slurm job (`scripts_slurm/render_book_GSE140291.sh`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`).
> The sandbox only edits the include and submits / polls the render.

## Trigger

Fire when:
- the heatmaps chapter of the GSE140291 main book is written, changed or re-rendered;
- a heatmap is added to `07_heatmaps.qmd` (it needs its neuron / glia pair here);
- the analyst asks for neuron-only or glia-only heatmaps, or for the EGFP+ / EGFP- fractions shown separately.

Do NOT fire when:
- the project is not GSE140291 (this module is for this analysis only);
- the task is the all-sample heatmaps themselves (`bulkRNAseq-main-analysis-report-book`,
  `general-figure-and-sample-styles-skill`).

## Why This Exists

Without it: every heatmap mixes the 16 neuronal and the 16 non-neuronal libraries, and the row z-score of almost
every gene is dominated by the neuron versus non-neuron difference (`LRT_Fraction` is the strongest effect of the
design), so structure within a fraction - tissue, facility - is washed out.

With it: each gene set is shown once per fraction, scaled and clustered within that fraction only, so the colon /
small intestine and Crick / Bern structure inside the neurons and inside the glia / non-neuronal cells is visible.

## Core Capabilities

1. One neuron heatmap and one glia heatmap for **every** heatmap of `07_heatmaps.qmd`: the top variable genes, the
   genes of interest, and the top-50 gene set (padj < 0.05) of each of the eleven comparisons - 13 pairs, 26 figures.
2. Subsets from the design factor `f_Fraction` (Neuronal = EGFP+ 'Pos', NonNeuronal = EGFP- 'Neg'), never from sample
   names; 16 samples each, asserted.
3. **Separate scaling and clustering**: row z-scores and the gene clustering (Euclidean, Ward.D2) are computed on the
   subset matrix only; nothing is shared with the other fraction or with the all-sample heatmaps.
4. Genes with zero variance (or no VST value) in a subset are dropped; the number and names are stated in the legend
   and in the summary table.
5. House heatmap helper `heatmap_samples()` (ComplexHeatmap, `general-figure-and-sample-styles-skill`): columns in
   design order and split by sample group, group and sample colours from the colour sheet, legends at the bottom.
6. Each heatmap has its own figure number, legend (gene set, subset, n samples, n genes, scaling) and pdf download;
   drop-downs pair the neuron heatmap (first) with the glia heatmap of the same gene set; a summary table (own number,
   xlsx download) lists every heatmap with genes shown and dropped.

## Input Formats

| input | source | used for |
|---|---|---|
| `vst.tsv` | `workdir/01_main_analysis/` (DESeq2 job) | variance-stabilised expression |
| `gene_variability.tsv` | `workdir/01_main_analysis/` | `CoVarOrder` -> top variable genes |
| `dge/GSE140291.comp_<n>.dge.tsv` | `workdir/01_main_analysis/dge/` | per-comparison top-50 genes at padj < 0.05 |
| `design.table.txt` | `design/` | `f_Fraction`, `sample.group`, sample order |
| `sample.name.and.group.colors.csv` | `design/` | group and sample colours (via `dfColors` in `_common.R`) |
| `GSE140291.analysis.settings.json` | `design/` | `exploratory.genes_of_interest`, padj threshold |

## Workflow

1. Edit the canonical include `templates/07b_heatmaps_neuron_glia.qmd` in this module.
2. Copy it into the book: `cp templates/07b_heatmaps_neuron_glia.qmd ../../analysis/01_main_analysis/` (the book copy
   must be identical; check with `cmp`).
3. `07_heatmaps.qmd` ends with the line `{{< include 07b_heatmaps_neuron_glia.qmd >}}` - the include is a subsection
   (`## Neuron and glia heatmaps`) of the heatmaps chapter, **not** a book chapter: it is not listed in `_quarto.yml`.
4. The include adds figures, so every later chapter's numbers move: render the whole book fresh
   (`sbatch scripts_slurm/render_book_GSE140291.sh` with `CHAPTERS` empty), never only chapter 07.
5. Run `scripts_slurm/check_book_GSE140291.sh` (check_report.py) until PASSED.

## Algorithm / Methodology

- Subset matrix: `vmat(gene_ids, samples)` of `07_heatmaps.qmd` (VST values, rows = gene symbols).
- Drop rows with `sd == 0` or `NA` within the subset (a constant row has no z-score; the house helper would otherwise
  paint it as 0).
- `heatmap_samples(m, dfColors, cluster_columns = FALSE, cluster_rows = TRUE, clustering_method_rows = "ward.D2")`:
  the helper's `z_rows = TRUE` scales the rows of the subset matrix, so the z-scores are subset-only.
- Per-comparison gene sets are the genes of the all-sample comparison heatmap (top 50 by padj, padj < 0.05), shown
  across all 16 samples of each fraction (also samples outside the comparison), so that every pair has 16 + 16 columns.
- The text states the EGFP- fraction is glia **plus** other non-neuronal cells, with the marker difference (Sox10,
  Plp1, Ptprc: mean VST EGFP- minus EGFP+) computed from `vst.tsv` at render time.

## Example Queries

- "Show the heatmaps of the heatmaps chapter separately for neurons and glia."
- "Add the neuron/glia pair for the new heatmap in 07_heatmaps.qmd."
- "Why does the glia heatmap of comp_4 show fewer genes than the neuron heatmap?"

## Example Output

See `examples/`: `heatmaps_neuron_glia_summary.example.tsv` (one row per heatmap, genes shown and dropped) and
`legend.example.txt` (one neuron and one glia legend as rendered).

## Output Structure

```text
html_local/01_main_analysis/07_heatmaps.htm                     section "Neuron and glia heatmaps"
html_local/01_main_analysis/report_figures/hm_ng_<set>_<neuron|glia>.{png,pdf}
   <set> = top_variable | genes_of_interest | comp_1 .. comp_11
html_local/01_main_analysis/report_tables/hm_neuron_glia_summary.xlsx
workdir/01_main_analysis/heatmaps_neuron_glia_summary.tsv       same summary, for the report and checks
```

## Dependencies

The book's renv (ComplexHeatmap, circlize installed by `scripts_slurm/add_renv_heatmap_GSE140291.sh`), `_common.R`,
`report_helpers.R` and `figure_style.R` of the book; objects of `07_heatmaps.qmd` (`vst`, `gv`, `NTOP`, `vmat()`,
`draw_hm()`), so the include must stay at the end of that chapter.

## Gotchas

You will want to subset the already-scaled all-sample matrix. Do not: the z-scores must be computed on the subset,
otherwise the fraction difference still sets the colours.

You will want to reuse the all-sample row order for the subset heatmaps. Do not: each subset is clustered on its own.

You will want to restrict a per-comparison heatmap to the comparison's samples within the fraction. Do not: within-
fraction comparisons (comp_4 .. comp_7) would leave the other fraction empty; show all 16 samples of each fraction
and say so in the legend.

You will want to call the EGFP- fraction "glia". Label it "Glia / non-neuronal (EGFP-)" and say that it contains glia
plus other non-neuronal cells.

You will want to make the include its own book chapter. Do not: it is a subsection of the heatmaps chapter, pulled in
with a Quarto include; it is not listed in `_quarto.yml`.

## Safety

- Reads only the analysis tables under `workdir/01_main_analysis/` and the design records; writes only the figures and
  tables of the render and `workdir/01_main_analysis/heatmaps_neuron_glia_summary.tsv`.
- No data under `data/` is touched; no old results are read.
- Renders as a Slurm job only.

### Checklist

- [ ] One neuron + one glia heatmap per heatmap of `07_heatmaps.qmd` (13 pairs at present), neuron first.
- [ ] 16 samples per subset, from `f_Fraction`.
- [ ] Own z-scores and clustering per subset; legend says so.
- [ ] Dropped zero-variance genes counted in the legend and the summary table.
- [ ] Book copy of the include identical to `templates/`; full fresh render; `check_report.py` PASSED.

## Agent Boundary

The agent edits the include and the heatmaps chapter, submits the render and the checks, and reports the summary
table. Scientific interpretation of the within-fraction patterns belongs to the result review chapter.

## Integration with Bio Orchestrator

Project-specific module, registered in `claude_skills/README.md` and in the module table of
`GSE140291-project-conventions` as "for this analysis only". Load together with
`bulkRNAseq-main-analysis-report-book` and `general-figure-and-sample-styles-skill` whenever the heatmaps chapter is
touched.

## Maintenance

Review when a heatmap is added to or removed from `07_heatmaps.qmd`, when the design's `f_Fraction` levels change, or
when the house heatmap helper changes. Staleness signal: the number of pairs in the summary table differs from the
number of heatmaps in the all-sample part of the chapter.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

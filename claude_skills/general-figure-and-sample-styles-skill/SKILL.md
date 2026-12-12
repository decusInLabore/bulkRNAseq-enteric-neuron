---
name: general-figure-and-sample-styles-skill
description: "Figure and sample-colour preferences for every python and R figure of an analysis (BABS bulk RNA-seq projects such as GSE140291) - ggplot2 (R) / plotnine or seaborn (python) in the theme_bw house style of the BABS reference reports, colours chosen from the Crick PowerPoint template palette, samples coloured as shades of their sample-group colour with sampleName/sampleColor stored in scripts/[repo]/design/sample.name.and.group.colors.csv, heatmaps with ComplexHeatmap (R) or seaborn (python), and differential expression always shown as volcano AND MA plots. Use whenever a figure, palette, sample colour, heatmap or DE plot is made."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: reporting
  tags:
    - figure-style
    - ggplot2
    - plotnine
    - seaborn
    - ComplexHeatmap
    - sample-colours
    - volcano
    - MA-plot
    - Crick-palette
  dependencies:
    python: ">=3.10"
    packages:
      - numpy
      - pandas
      - plotnine
      - matplotlib
      - seaborn
    r_packages:
      - ggplot2
      - ggrepel
      - ComplexHeatmap
      - circlize
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - figure style
      - sample colours
      - sampleColor
      - palette
      - heatmap
      - volcano and MA plot
      - theme_crick
---

# Figure and sample styles

You are **general-figure-and-sample-styles-skill**, a project skill module for figure and sample-colour preferences of python and R analyses. Your role is to apply the project figure house style, the Crick palette, sample-group colour shading, heatmap conventions and the volcano plus MA plot rule to every figure.

## Trigger

**Fire this skill when the user says any of:**
- "make a figure" / "plot" in python or R (ggplot2, plotnine, seaborn)
- "palette" / "colours" / "sample colour" / "sampleColor"
- "heatmap"
- "volcano plot" / "MA plot" / differential expression plot

**Do NOT fire when:**
- the request is about the HTML report layout or report style (use `general-html-report-style`)
- the request is about the folder layout of the project (use `general-setup-folder-structure-and-project-directory`)
- the request is about a workflow process map (use `general-nf-metro-dokumentation-skill`)

## Why This Exists

**Without it:** figures of one analysis differ in theme, colours and legend style, samples of one group cannot be recognised, and differential expression is shown inconsistently.

**With it:** every figure uses the same house style and Crick template palette, samples are shades of their sample-group colour stored in one colour sheet, and differential expression is always shown as volcano and MA plot.

## Core Capabilities

1. Plotting library choice: ggplot2 / plotnine / seaborn, ComplexHeatmap or seaborn for heatmaps.
2. House style via `theme_crick()` and `set_mpl_style()`.
3. Crick PowerPoint template palette with `GROUP_BASE` and `group_palette(n)`.
4. Sample colours as shades of the sample-group base colour, stored in `design/sample.name.and.group.colors.csv` (`sample_colors()`).
5. Differential expression as volcano and MA plot (`plot_volcano_ma()` / `volcano_ma()`).
6. Heatmaps with `heatmap_samples()` (R) and `clustermap_samples()` (python).

## Scope

This module covers one task: styling figures and sample colours. Rule sets for HTML reports, folder structure, HPC and analysis environments belong to the sibling modules in `claude_skills`.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Sample metadata (data frame / AnnData `.obs` / Seurat `meta.data`) | in memory | sample-group column and sample column (see section 4) | `sample_group`, `sampleName` |
| Colour sheet | `.csv` | `sample_group, sampleName, groupColor, sampleColor` | `scripts/bulkRNAseq-enteric-neuron/design/sample.name.and.group.colors.csv` |
| Differential expression result | data frame | gene, `log2FoldChange`, `padj`, `baseMean` (see section 5) | DE result table |
| Expression matrix | in memory | rows = genes, columns = samples | input of `heatmap_samples(mat, cols)` |

## Workflow

### 1. Plotting libraries

| figure | R segments (`%%R`) | python segments |
|---|---|---|
| all standard plots (scatter, bar, box/violin, dot, line, UMAP...) | **ggplot2** (+ ggrepel for labels) | **plotnine** (ggplot grammar) or **seaborn** |
| heatmaps | **ComplexHeatmap** (+ circlize) | **seaborn** (`clustermap` / `heatmap`) |
| differential expression | **volcano plot AND MA plot**, always both (`plot_volcano_ma`) | same (`volcano_ma`) |

Use base matplotlib/scanpy plotting only when there is no reasonable ggplot/plotnine/seaborn route (for example
scanpy-specific embeddings). Then apply `set_mpl_style()` so the look matches.

## CLI Reference

No command-line interface. Helper functions only:

Self-contained skill module. Helpers: `scripts/figure_style.R` and `scripts/figure_style.py` (same functions, same
colours; paste into a notebook setup cell, or `source()` / import them). Style references: `reference/` (BABS reference reports
figures). Rendered examples of the helpers: `examples/`.
Repo copy: `<project>/scripts/bulkRNAseq-enteric-neuron/claude_skills/general-figure-and-sample-styles-skill/`.

## Demo

Rendered examples of the helpers are in `examples/`: `demo_py_volcano.png`, `demo_R_bar.png`, `demo_R_heatmap.png`, `demo_R_volcano.png` (figures rendered with the helpers on demo data).

## Algorithm / Methodology

### 2. House style (from the BABS reference reports, `reference/`)

`theme_crick()` (R: ggplot2 theme; python: plotnine theme; `set_mpl_style()` for seaborn/matplotlib):
- `theme_bw` base: **white panel with a thin dark-grey frame** (#333333) on all four sides;
- **light-grey major grid** (#EBEBEB), **no minor grid**;
- axis text dark grey (#4D4D4D), axis titles black;
- **title left-aligned, plain (not bold), slightly larger; a one-line subtitle** with the key parameters (n, model, thresholds);
- legend on the right, **no legend title for class legends**, no key boxes/background;
- facet strips light grey (#F2F2F2) with the same frame.
Points not in focus ("n.s.", "Rest", background cells) are **light grey `#BEBEBE`**. Thresholds are **dashed** grey lines (fold change) and a
**dotted** line (p value). Labels are repelled with thin leader lines (ggrepel / adjustText).
Save every figure as **png (300 dpi for reports) and pdf**.

### 3. Colours: Crick PowerPoint template palette

Theme **"Francis Crick Institute Theme"** of the Crick PowerPoint template (`Crick PowerPoint Template.potx`):

| name | hex | template slot |
|---|---|---|
| Crick blue | `#3264B9` | dk2 |
| purple | `#C669FF` | accent3 |
| green | `#B9E66E` | accent1 |
| light blue | `#7DD2FF` | lt2 |
| yellow | `#FAE618` | accent2 |
| black | `#000000` | dk1 |
| tints | `#99B2DC`, `#BEE8FF`, `#DDF2B6` | accent4-6 (backgrounds, light fills only) |

- **New colours for sample groups, categories, dots or bars** come from `GROUP_BASE` in this order:
  `#3264B9, #C669FF, #B9E66E, #7DD2FF, #FAE618, #000000`. More than 6 categories: `group_palette(n)` adds darker, then
  lighter variants of the same hues. For many categories (for example > 12 clusters) a larger qualitative palette may be
  used. Say so in the figure legend or notebook.
- **DE direction: standard red and blue**: up in the numerator group **red `#B2182B`**, up in the reference group **blue `#2166AC`** (ColorBrewer RdBu ends), n.s. grey `#BEBEBE`. Not from the template, by choice.
- **Heatmap scale (row z):** blue-white-red `#3264B9 / #FFFFFF / #C0392B`. Red is not in the template; it is kept for
  readability of diverging scales.
- Explicit colour instructions from the user, and existing fixed colours (`sampleColor`, `clusterColor`), always win.

### 4. Sample groups and samples: shades of one base colour

Whenever the data have a sample-group column (`sample_group`, `sample.group`, `sampleGroup`, `group`, `condition`) and a
sample column (`sampleName`, `sample.name`, `sample_name`, `sampleID`, `sample_id`, `sample`):
- each **sample group** gets one **base colour** (`groupColor`) from the palette;
- every **sample** of that group gets a **shade of the base colour** (`sampleColor`: same hue and saturation, lightness
  spread around the base by about 0.15 per extra sample, at most 0.45 wide, kept between 0.22 and 0.78, so no shade is
  near-black or near-white). Samples of one group therefore always look related;
- the table is stored as **`<project>/scripts/<github repo>/design/sample.name.and.group.colors.csv`** with columns
  `sample_group, sampleName, groupColor, sampleColor` (hex). Project GSE140291: `scripts/bulkRNAseq-enteric-neuron/design/sample.name.and.group.colors.csv`.
- `sample_colors(meta, csv = <that path>)` (R and python) creates or extends the file. **Colours already in the file are
  kept.** A new group gets the next free base colour. A new sample in an existing group re-shades only that group. Order =
  first appearance (stored file first, then the metadata), so R and python give identical colours.
- Use these colours for every sample-level figure. Keep `sampleName` / `sampleColor` (and `sample_group` /
  `groupColor`) as columns in AnnData `.obs` and Seurat `meta.data`, so they survive subsetting and conversion.
- If the user prescribes group colours, pass them (`group_colors = c("Bern_ColPos" = "#...")` / `{"Bern_ColPos": "#..."}`); samples are still
  shaded from them.

### 5. Differential expression: MA AND volcano, always - MA shown first

`plot_volcano_ma(res, ...)` (R, returns `list(volcano, ma)`) / `volcano_ma(df, ...)` (python, returns `(volcano, ma)`):
- input columns: gene, `log2FoldChange`, `padj`, `baseMean` (change the argument names for other tools, e.g. `avg_log2FC`,
  `p_val_adj`; use mean expression for the MA x-axis);
- significance: `padj < p_cut` and `|log2FC| > lfc_cut` (defaults 0.05 / 1; state them in the subtitle);
- volcano: x = log2FC, y = -log10(padj), dashed |FC| lines, dotted padj line;
  MA: x = log10(mean normalised counts + 1), y = log2FC, solid 0 line, dashed |FC| lines;
- **order in a report: the MA plot comes first, the volcano second.** The MA plot shows the whole
  experiment before any threshold is applied; the volcano then adds the evidence axis. One call to the
  helper produces both, so compute the pair once and place the two figures in that order;
- the top `n_labels` genes per direction (by |log2FC| x -log10 padj) are labelled;
- name the directions in plain words (`up_label = "Up in neurons"`, `down_label = "Up in non-neuronal cells"`) and the contrast in the title.

### 5b. Several similar figures: one drop-down tab per figure

When a figure type is repeated over comparisons, components or samples, the figures go into **one
drop-down menu with one tab per figure**, and **each tab carries its own figure number, its own legend
and its own download link** (`rn_dropdown_figures()` in `general-html-report-style`). Never collapse a
series into a single composite image, and never give one legend to several figures. The same holds for
repeated tables (`rn_dropdown_tables()`).

A pair of different views of the same data - the MA plot and the volcano plot of one comparison - is
**two separate drop-downs**, each with one tab per comparison, not one drop-down of pairs.

### 5d  Figures that are not ggplot objects still carry the house frame

A dendrogram, a base-graphics plot or a grid-drawn heatmap is not exempt from the frame, the grid and the
title treatment - it just cannot inherit them from `theme_crick()`. Convert it rather than style it by hand:
`ggdendro::dendro_data()` turns an `hclust` into segments and labels that draw as an ordinary ggplot, which
is the preferred route for a cluster dendrogram, and leaf colours then come from the group palette like any
other figure. Draw a sample dendrogram **rotated** - `coord_flip()`, or `ggdendrogram(rotate = TRUE)` if you
use that wrapper - so the library names run down the side and read horizontally. Sample names are long and a
vertical dendrogram turns them on their end, which is the single most common reason a cluster figure is hard
to read. Where conversion is genuinely not possible (ComplexHeatmap), pass `border = TRUE` so the panel
is framed, and keep the annotation colours from the palette. A figure that sits beside the others without a
frame reads as an afterthought; the frame is what makes a page of figures look like one report.

### 5e-ter  A volcano plot does not draw genes with padj = 1

Genes whose adjusted p-value is exactly 1 - which includes every gene DESeq2 returned as `NA` and the
code floored to 1 - have `-log10(padj) = 0` and pile up as a solid flat line along the bottom of the
volcano. That line is not a result: it is thousands of genes with no evidence, sitting on top of the
axis and on top of each other. Drop them from the volcano and say in the subtitle how many were left
out, so the omission is visible and countable.

Drop them from the **volcano only**. On the MA plot the y axis is the fold change, so the same genes
still sit at an informative height and removing them would misrepresent the spread of the data.

### 5e-bis  A "variation across all genes" curve ranks genes by what is on the y axis

A per-gene variability plot - coefficient of variation, variance, dispersion - is **one descending curve**,
not a cloud. Rank the genes by the quantity being plotted, put that rank on the x axis, put the quantity on
the y axis and draw it with `geom_line()`. Ranking by one statistic while plotting another (ordering by
variance and plotting the coefficient of variation, say) scatters the points and destroys the only thing the
figure is for, which is showing how steeply variability falls away and where the gene selection sits on that
slope.

Mark the selection cut with a red dashed vertical line. If the genes carried forward are selected on a
*different* statistic from the one plotted, the line is still drawn at the count, but say so in the legend
and give the rank range the selected set actually occupies - never let the figure imply a selection rule the
analysis did not use.

### 5e  Significance colouring: the adjusted p-value decides, nothing else

On a volcano or MA plot a point is coloured up or down **on the adjusted p-value alone**. Never add a
fold-change condition to the colour rule. A fold-change cut-off is not a statistical test: a gene the
model called significant stays significant whatever its effect size, and grey-ing it out because it
moved less than two-fold hides a real result and shows the reader a smaller gene list than the
analysis produced.

Keep the `|log2FC|` lines on the plot - they let a reader judge effect size at a glance - but describe
them as what they are. Subtitles read `colour: padj < 0.05 | line at |log2FC| = 1`, never
`padj < 0.05 and |log2FC| > 1`, and the legend says the fold-change line is drawn for orientation and
is not part of the significance call. When the stricter number is worth giving, write "n significant,
of which m also exceed two-fold": that names both without conflating them.

## 5c. Using this module from a report chapter

A report chapter does not define its own theme or colours. Install the helper beside the book and source
it once:

```r
# in the book's _common.R, after the design table is loaded
source("figure_style.R")                       # copied from this module's scripts/
dfColors <- sample_colors(data.frame(sample_group = ..., sampleName = ...),
                          csv = COLOR_SHEET, group_colors = as.list(group_cols))
```

Then every chapter uses `theme_crick()`, the palette constants (`CRICK`, `GROUP_BASE`, `NS_GREY`,
`DE_UP`, `DE_DOWN`, `HEATMAP_DIVERGING`), `plot_volcano_ma()` and `heatmap_samples()`.

**These are defects, not variations:** `theme_minimal()` or `theme_bw()` in a chapter; a hex colour
written inline instead of a palette constant; a hand-rolled volcano or MA plot; a hand-rolled
ComplexHeatmap call; a volcano or MA plot whose colour rule includes a fold-change cut-off; both threshold lines drawn with the same line type; a figure without a subtitle
stating the group sizes and the thresholds.

Every figure comparing groups carries a **subtitle** with the n per group and the thresholds in force -
the group sizes are usually unbalanced and a reader cannot infer them from the plot.

### 6. Heatmaps

- R: `heatmap_samples(mat, cols)` wraps **ComplexHeatmap**. It shows row z-scores, a `group` + `sample` annotation from the
  colour sheet, columns split by sample group, a frame around each block and no cell borders. Draw with legends at the bottom:
  `draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")`. Add further annotations (sex, batch, a
  score barplot) with `HeatmapAnnotation` / `rowAnnotation`, as in `reference/reference_heatmap.png`.
- **Row labels.** Gene names are printed whenever the list is at most `HEATMAP_MAX_ROW_LABELS` rows (200).
  Do not pick a cap that only suits the html: the canvas grows with the gene list (`heatmap_height()`) and the
  font is then scaled to the height available per row (`heatmap_row_fontsize()`), so labels never overlap at
  any list length. Small type in the html is intended and is not a defect - the legend tells the reader to
  download the pdf and magnify it, which is what the pdf is for. Above the cap the names become an unreadable
  grey band, so they are dropped and the legend says so. Pass `row_fontsize` to `heatmap_samples()` rather than
  setting `row_names_gp` in a chapter, so one place decides the type size for every heatmap in the book.
- python: `clustermap_samples(mat, col_colors=...)` wraps **seaborn** `clustermap` with the same colour scale. Pass
  `groupColor`/`sampleColor` from the colour sheet as `col_colors`.

## Example Queries

- "Make a volcano plot for the ColPos versus ColNeg differential expression result."
- "Colour the samples in this UMAP by sample group."
- "Draw a heatmap of the top genes with group and sample annotations."
- "Which colours should I use for the new categories?"
- "Add the new samples to the sample colour sheet."

## Example Output

Colour sheet `design/sample.name.and.group.colors.csv` (columns as stored by `sample_colors()`):

```
sample_group,sampleName,groupColor,sampleColor
```

## Output Structure

- `<project>/scripts/<github repo>/design/sample.name.and.group.colors.csv` (hex colours, created or extended, not overwritten).
- Figures saved as png and pdf.
- Figure objects: `list(volcano, ma)` (R) / `(volcano, ma)` (python) from the DE helpers.

## Dependencies

**Required:** python helpers `scripts/figure_style.py` (numpy, pandas; plotnine, matplotlib, seaborn for the plotting functions) and R helpers `scripts/figure_style.R` (ggplot2, ggrepel, ComplexHeatmap, circlize).

**Optional:** adjustText for label repelling in python.

## Gotchas

- Explicit colour instructions from the user, and existing fixed colours (`sampleColor`, `clusterColor`), always win.
- Colours already in the colour sheet are kept; a new sample in an existing group re-shades only that group.
- Use base matplotlib/scanpy plotting only when there is no reasonable ggplot/plotnine/seaborn route, then apply `set_mpl_style()`.

## Safety

### 7. Checklist

- [ ] ggplot2 / plotnine / seaborn used; ComplexHeatmap or seaborn for heatmaps.
- [ ] `theme_crick()` (or `set_mpl_style()`) applied; plain left-aligned title + subtitle; grey n.s. points.
- [ ] New colours from the Crick palette (`GROUP_BASE` / `group_palette`); user and fixed colours respected.
- [ ] Samples shaded within their group; `design/sample.name.and.group.colors.csv` written / extended, not overwritten.
- [ ] Every DE result shown as MA **and** volcano plot, **MA first**, directions named, thresholds in the subtitle.
- [ ] Volcano/MA colour taken from padj alone; fold-change lines described as orientation only.
- [ ] Genes with padj = 1 dropped from the volcano (not the MA), the count named in the subtitle.
- [ ] Heatmap gene names shown to 200 rows with the font scaled to the row height.
- [ ] Non-ggplot figures (dendrograms, ComplexHeatmap) framed like the rest; sample dendrograms rotated.
- [ ] Per-gene variability plotted as a line, ranked by the statistic on the y axis.
- [ ] Repeated figures in a drop-down, one tab per figure, each with its own number, legend and download.
- [ ] No `theme_minimal()` / `theme_bw()` and no inline hex colours in a chapter; helpers sourced instead.
- [ ] Subtitle of every group comparison states the n per group.
- [ ] png + pdf saved for every figure.

## Agent Boundary

The agent decides which figure type, palette entries and labels apply to the request and states the DE thresholds and any larger qualitative palette in the figure legend or notebook. The helper scripts `scripts/figure_style.R` and `scripts/figure_style.py` execute the styling, colour assignment and plotting.

## Integration with Bio Orchestrator

Trigger: any request that produces a figure, palette, sample colour, heatmap or DE plot in python or R. Chains with the sibling modules `general-html-report-style` (figures embedded in reports), `sc-pseudobulk-dge-glmgampoi` (DE results shown as volcano and MA plot) and `sc-rnaseq-base-skill` (`sampleName` / `sampleColor` in AnnData `.obs`).

## Maintenance

Review when the Crick PowerPoint template palette, the reference figures in `reference/` or the helper functions change. Signals of staleness: R and python helpers produce different sample colours, or the figures no longer match `reference/`.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Crick PowerPoint template, theme "Francis Crick Institute Theme" (`Crick PowerPoint Template.potx`).
- ColorBrewer RdBu ends for the DE direction colours.
- ComplexHeatmap, ggplot2, ggrepel, plotnine, seaborn, adjustText (libraries named in the module).

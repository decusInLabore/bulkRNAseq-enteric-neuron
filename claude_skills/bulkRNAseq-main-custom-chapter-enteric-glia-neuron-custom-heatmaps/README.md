# bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps

**Project-specific module - project GSE140291, this analysis only.**

Adds the subsection *Neuron and glia heatmaps* to the heatmaps chapter (`analysis/01_main_analysis/07_heatmaps.qmd`)
of the main book: every heatmap of the chapter (top variable genes, genes of interest, the top-gene set of each of
the eleven comparisons) is also drawn as two separate heatmaps - **Neurons (EGFP+)**, the 16 `f_Fraction` Neuronal
samples, and **Glia / non-neuronal (EGFP-)**, the 16 `f_Fraction` NonNeuronal samples (glia plus other non-neuronal
cells) - each with its own row z-scores and gene clustering, the house heatmap helper, own figure number, legend
and download. Genes without variance in a subset are dropped and counted.

| file | role |
|---|---|
| `SKILL.md` | the rules |
| `templates/07b_heatmaps_neuron_glia.qmd` | canonical include; copy into the book folder, pulled in by the last line of `07_heatmaps.qmd` |
| `examples/` | example summary table and legends from the render |

Render: full fresh book render `sbatch scripts_slurm/render_book_GSE140291.sh`, then
`sbatch scripts_slurm/check_book_GSE140291.sh` until PASSED.

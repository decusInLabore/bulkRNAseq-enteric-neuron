---
name: bulkRNAseq-programs-CollecTRI-DoRothEA
description: "Transcription-factor (TF) activity from bulk RNA-seq results with decoupleR and signed regulons: CollecTRI as the primary resource scored with ulm, DoRothEA confidence A-C as the robustness check (per-comparison Spearman of the shared-TF scores and concordance of the significant calls). Covers the mode of regulation (mor +1 activating / -1 inhibiting) and how ulm uses it, minsize, the contrast-level (DESeq2 Wald statistic) and sample-level (gene-centred VST) inputs, BH within each column, the translation of UniProt accessions that the OmnipathR orthology translation leaves in the mouse regulons (e.g. Ahr = Q3U5D9), the TF own-expression check (activity is not TF expression), the figures (top-25 TF bars, comparison x TF heatmap, sample heatmaps all / neuron / glia, regulon target plots incl. TFs of interest such as Ahr, CollecTRI vs DoRothEA scatter), bioLOGIC gene-view links, the book chapter template and the Slurm runners. Builds on bulkRNAseq-programs-decoupler."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, decoupler, collectri, dorothea, tf-activity, transcription-factor, regulon, footprint, ulm]
  dependencies: {python: ">=3.10", packages: []}
  openclaw:
    requires: {bins: [Rscript, sbatch]}
    always: false
    os: [linux]
    trigger_keywords: [CollecTRI, DoRothEA, TF activity, transcription factor activity, regulon, mode of regulation, mor, ulm, Ahr activity, footprint]
---

# TF activity with CollecTRI (primary) and DoRothEA (robustness check)

You are **bulkRNAseq-programs-CollecTRI-DoRothEA**. Your role is to infer transcription-factor activities from the
differential-expression statistics and the sample expression of a bulk RNA-seq project with signed regulons, to check
them against a second resource and against the TF's own expression, and to report them as what they are: signed,
inferred footprint scores, not measured TF activity or TF expression. The shared infrastructure (resource cache,
gene universe, input builders, `dcp_run()`, book scaffold) is `bulkRNAseq-programs-decoupler`; read it first.

> **Cluster first (house rule):** ALL compute of this module runs as Slurm jobs on the institute cluster (account and
> partition from `general-hpc-connection-skill`): the Ensembl UniProt map fetch (`scripts/run_fetch_uniprot_map.sh`),
> the activity job (`scripts/run_tf_activity.sh`) and the chapter test-render (`scripts/run_render_chapter.sh`). Project
> copies live in `<repo>/scripts_slurm/` (`fetch_uniprot_map_<id>.sh`, `tf_activity_<id>.sh`, `render_tf_chapter_<id>.sh`).
> The sandbox / login node only edits files, submits and polls jobs and reads results back. No sandbox fallback.

## Trigger

Fire when TF activity is planned or run on bulk RNA-seq DE results, when a TF (e.g. Ahr) is asked about at the
activity level, or when the TF chapter of the pathway / TF activity book is written.

Do NOT fire for signalling pathways (`bulkRNAseq-programs-PROGENy-signaling`), for gene-set enrichment against the
viewer categories (`bulkRNAseq-main-category-enrichment`), or for the expression of a TF gene itself (that is the DE
table). Run order: after the DE analysis and after the decoupler fetch job, in the activity book.

## Why This Exists

Without it: TF activity is run on the default (human) regulon or on fold changes of significant genes only, the sign
of the regulon is ignored, a quarter of the mouse regulons silently stays under UniProt accessions (Ahr included),
the score is written up as "TF X is up", and nobody checks whether a second resource or the TF's own mRNA agrees.

With it: signed regulons with accessions translated through the counts' own Ensembl release, ulm on every tested
gene, BH within each comparison / sample, DoRothEA agreement per comparison, an own-expression flag per TF, and
figures that show the regulon behind each score.

## Core Capabilities

1. Regulon preparation: UniProt accession translation (`tf_read_uniprot_map()`, `tf_translate_uniprot()`) then
   `dcp_clean_network()` (`tf_prepare_regulon()`), with per-resource logs.
2. ulm activities at contrast level (Wald `stat`, all Wald comparisons) and sample level (gene-centred VST), CollecTRI and
   DoRothEA, via `dcp_run()`; annotation of significance and direction (`tf_annotate_long()`).
3. Robustness: `tf_agreement()` / `tf_merge_resources()` (Spearman rho, sign agreement, concordance of calls).
4. Own-expression check: `tf_own_expression()` (contrast level), `tf_own_expression_samples()` (sample level).
5. Target tables (`tf_target_table()`) for the top TFs per comparison and the TFs of interest.
6. Figures: `tf_barplot()`, `tf_contrast_heatmap()`, `tf_sample_heatmap()`, `tf_target_scatter()`, `tf_resource_scatter()`;
   links: `tf_gene_url()`.
7. Chapter template `templates/03_tf_activity.qmd.template`; Slurm runners.

## Input Formats

| input | file | required columns |
|---|---|---|
| cached regulons | `workdir/<book>/resources/collectri_<org>.tsv`, `dorothea_<org>_ABC.tsv` (decoupler fetch job) | `source`, `target`, `mor` (+ `confidence`) |
| Ensembl UniProt map | `workdir/<book>/resources/ensembl_<release>_<org>_uniprot.tsv.gz` (fetch_uniprot_map job) | `gene_stable_id`, `xref`, `db_name` |
| DE tables | `workdir/<de_book>/dge/<project_id>.<comparisonID>.dge.tsv` | `gene_id`, `gene_name`, `baseMean`, `log2FC`, `stat`, `pvalue`, `padj` |
| VST | `workdir/<de_book>/vst.tsv` | `gene_id`, `gene_name`, one column per `sample.id` |
| design / model | `design/design.table.txt`, `design/model.table.txt` | `sample.id`, `sample.group`, `f_Fraction`; Wald `DGE` rows |
| annotation | `data/rsem.count.txt` | `gene_id`, `gene_name` (same Ensembl release as the UniProt map) |

## Workflow

1. Prerequisites: module renv and resource cache from `bulkRNAseq-programs-decoupler` (fetch job done).
2. **UniProt map, once**: instantiate `scripts/run_fetch_uniprot_map.sh` (`@@ENSEMBL_RELEASE@@` = release of the counts,
   e.g. 105; species / prefix e.g. `mus_musculus` / `Mus_musculus.GRCm39`), submit. It writes the gz table and
   `ensembl_uniprot_provenance.json` (URL, md5, job) and skips the download when the file exists.
3. Copy `scripts/tf_activity_helpers.R` and `scripts/tf_activity.R` into `analysis/<book>/R/` (beside
   `decoupler_helpers.R`); instantiate `scripts/run_tf_activity.sh` into `scripts_slurm/tf_activity_<id>.sh`
   (`@@TFS_OF_INTEREST@@`, colon-separated, e.g. `Ahr`), submit. Run time ~20 min for 11 comparisons + 32 samples
   (decoupleR 2.16 ulm is ~18 s per input column with CollecTRI; 2 CPUs, 16 GB is plenty).
4. Copy `templates/03_tf_activity.qmd.template` into the book as `<nn>_tf_activity.qmd`, add it to `_quarto.yml`
   (render list **and** sidebar, same order; `output-ext: htm` as the other chapters), test-render it with
   `scripts/run_render_chapter.sh` (`CHAPTER=<nn>_tf_activity.qmd`). Never two renders of one book at once.
5. Read the numbers for the hand-over from the saved tables (`significant_tf_counts.tsv`, `collectri_vs_dorothea_contrast.tsv`,
   the long tables), never from the console.

## Algorithm / Methodology

### Signed regulons and ulm

- `mor = +1`: the TF activates the target; `mor = -1`: the TF represses (inhibits) it. CollecTRI and DoRothEA are signed;
  `dcp_clean_network()` keeps `mor` as the edge weight and drops pairs with conflicting signs.
- **ulm** regresses the input value of every gene on the TF's weights (targets ±1, all other genes 0) and returns the
  t-value of the slope as the score. The sign is used: activated targets up **and** repressed targets down both raise
  the score. A TF whose targets are mostly repressed scores positive when those targets go down.
- `minsize = 5` expressed targets (decoupler default); TFs below are not scored, counted per comparison.
- BH **within each input column** (comparison or sample) and resource; **padj < 0.05** is the only threshold; no
  score cut-off, no fold-change cut-off anywhere (also not in the target plots).
- CollecTRI is primary (larger, signed, benchmarked better for TF activity); DoRothEA A-C is the check. Do not combine
  them into one network, and do not use ORA / a significance cut-off on the input genes.

### UniProt accessions in the mouse regulons

The OmnipathR human->mouse translation leaves a share of sources and targets as UniProt accessions (2026-12 cache:
CollecTRI 228 of 1114 sources, 1006 of 6110 targets; DoRothEA 77 of 399 sources, 1657 of 8592 targets; Ahr only as
Q3U5D9). The module translates them with the Ensembl `uniprot.tsv` of the **same release as the counts** (accession ->
`gene_stable_id` -> `gene_name` of the counts annotation; isoform suffixes stripped). Only **unique** mappings are used;
edges whose source or target remains an accession (ambiguous or not in the release) are dropped; duplicates created by
the translation are collapsed by `dcp_clean_network()` afterwards. An identifier that matches the accession pattern but
is a gene symbol of the annotation stays a symbol. Raw cache files are never edited; the translation table
(`uniprot_translations.tsv`) and counts (`regulon_preparation_log.tsv`) are written and reported. This is the one
deliberate exception to the decoupler module's "no repair" rule for symbols (analyst decision 2026-12-13, GSE140291).

### Robustness check (DoRothEA A-C)

Per input column, on the TFs scored by both: Spearman rho of the scores, share with the same sign, significant calls in
both (same / opposite direction), in one only, and `frac_collectri_sig_confirmed` (CollecTRI-significant shared TFs that
DoRothEA calls significant in the same direction). Report the median and range of rho across comparisons and every
"significant in both, opposite direction" pair.

### TF own-expression check

For each scored TF and comparison: is the TF a gene symbol of the annotation, is it expressed (tested in that
comparison's DE fit), and how did its own mRNA change (up / down at padj < 0.05, else n.s.). Significant TF scores are
flagged when the TF gene is not expressed (or is a complex) and when the own mRNA changed significantly in the opposite
direction. At sample level, Spearman rho (BH over TFs) between the TF's sample scores and its own centred VST. The flags
are information, not filters: activity is often set post-translationally, and family members share targets.

### Figures (house figure style, colours from the colour sheet)

| figure | content |
|---|---|
| top-25 bars | per comparison, top 25 TFs by \|score\|, red / blue at padj < 0.05 (higher / lower in the first group), grey n.s.; drop-down over comparisons |
| comparison x TF heatmap | TFs significant in >= 1 comparison, comparisons in model order (not clustered), `*` padj < 0.05, symmetric scale capped at the 99th percentile |
| sample heatmaps | top-N (default 50) TFs by sample-score variance among TFs significant in >= 1 comparison; all samples, **plus neuron-only and glia/non-neuronal-only** heatmaps (project custom-heatmap rule), each with own row z-scores and clustering, house `heatmap_samples()` |
| regulon target plots | per TF and comparison: Wald stat (y) vs ulm weight (x): repressed targets (-1) and activated targets (+1) jittered, **all non-target genes (0) as violin + box**, least-squares line over all genes (= the ulm model; the chapter asserts its t-value equals the ulm score); targets coloured by their own padj < 0.05; top-N significant TFs per comparison (faceted) and every TF of interest (e.g. Ahr) in all comparisons |
| CollecTRI vs DoRothEA | per comparison, scores of the shared TFs coloured by concordance of the calls, rho in the subtitle |

### Gene links

Every TF name in a shown table links to the bioLOGIC gene view, `https://<site>/<viewer>/gene-view?gene=<symbol>`
(`tf_gene_url()`; viewer name from the settings record), shown always; the Excel downloads carry a `url_gene_view`
column. Sources that are not gene symbols (complexes such as AP1, NFKB) get no link.

## CLI Reference

| script | where | purpose |
|---|---|---|
| `scripts/run_fetch_uniprot_map.sh` | Slurm template (`@@...@@`; `FORCE=1` re-fetches) | Ensembl UniProt cross-references of the counts' release + provenance |
| `scripts/run_tf_activity.sh` | Slurm template (`TFS_OF_INTEREST`, `N_TOP_TARGETS`, `N_SAMPLE_HEATMAP`, `MINSIZE`, `PADJ`) | the activity job |
| `scripts/tf_activity.R` | inside the container (called by the runner; `TFA_*` environment) | driver: regulons, inputs, ulm, agreement, own expression, target tables, parameters |
| `scripts/tf_activity_helpers.R` | sourced by job and chapter | the `tf_*` functions |
| `scripts/run_render_chapter.sh` | Slurm template (`CHAPTER=`) | test-render of the chapter |

Placeholders: `@@PROJECT@@ @@PROJECT_ID@@ @@REPO@@ @@BOOK@@ @@DE_BOOK@@ @@ORGANISM@@ @@ACCOUNT@@ @@IMAGE@@ @@ENSEMBL_RELEASE@@
@@ENSEMBL_SPECIES@@ @@ENSEMBL_PREFIX@@ @@TFS_OF_INTEREST@@`.

## Example Queries

- "Infer TF activities for all comparisons with CollecTRI and check them with DoRothEA."
- "Is Ahr activity different between the facilities?"
- "Which TFs are significant in comp_1 and is the TF itself differentially expressed?"
- "How well do CollecTRI and DoRothEA agree?"

## Example Output

```text
UniProt map: 56619 accessions (ambiguous 378, mapped 56241)
collectri  source_accessions 228 mapped 220 | target_accessions 1006 mapped 988 | edges 39961 -> 38339, 1105 TFs
dorothea   source_accessions 77 mapped 76   | target_accessions 1657 mapped 1627 | edges 29057 -> 28558, 398 TFs
TF ACTIVITY OK
```
Real records of a run: `examples/` (significant counts, DoRothEA agreement, Ahr status of GSE140291).

## Output Structure

```text
workdir/<book>/resources/ensembl_<rel>_<org>_uniprot.tsv.gz, ensembl_uniprot_provenance.json
workdir/<book>/tf_activity/
  collectri|dorothea_contrast|sample_ulm_long.tsv     all scores (source, condition, score, p_value, padj, n_targets_used, significant, direction)
  *_ulm_score_wide.tsv, *_ulm_padj_wide.tsv          TF x comparison / sample
  significant_tf_counts.tsv                          per resource, level, column
  collectri_vs_dorothea_contrast.tsv / _sample.tsv / _contrast_pairs.tsv
  collectri_tf_own_expression_contrast.tsv / _sample.tsv
  collectri_tfs_significant_any_comparison.tsv, collectri_tfs_sample_heatmap.tsv, collectri_target_plot_selection.tsv
  collectri_target_tables.tsv, dorothea_target_tables_tfs_of_interest.tsv, tfs_of_interest_status.tsv
  regulon_preparation_log.tsv, uniprot_translations.tsv, regulon_coverage.tsv, <res>_<org>_network_used.tsv
  tf_activity_parameters.json, tf_activity_sessionInfo.txt
analysis/<book>/<nn>_tf_activity.qmd  ->  html_local/<book>/<nn>_tf_activity.htm (+ report_figures/, report_tables/)
```

## Dependencies

As `bulkRNAseq-programs-decoupler` (module renv: decoupleR 2.16, data.table, dplyr, ggplot2, ggrepel, patchwork,
ComplexHeatmap, circlize, DT, openxlsx, htmltools, jsonlite) plus the house `figure_style.R` / `report_helpers.R` of the
book. `curl` on the compute node for the UniProt map fetch only.

## Gotchas

**Ahr (and ~200 other TFs) hide behind UniProt accessions.** In the OmnipathR mouse CollecTRI / DoRothEA, Ahr is not
listed as `Ahr` but as `Q3U5D9` (TrEMBL). A `grep Ahr` on the regulon says "absent". Check
`tfs_of_interest_status.tsv` (`in_raw_via_accession`) before writing that a TF is not covered.

**Do not translate with a different annotation.** Use the Ensembl release of the counts; a newer UniProt / Ensembl
mapping gives symbols that are not in the gene universe.

**Sign conventions.** A positive score for `A_vs_B` = higher inferred activity in A; a negative score is lower inferred
activity, not "repressor". `mor = -1` targets going down raise the score. Check the comparison direction in the model
table before writing a sentence.

**Activity is not TF expression.** Many strongly scored TFs have unchanged or opposite own mRNA; the own-expression table
is shown next to the scores so this is visible. Never write "X is activated" / "X is upregulated" from a score.

**Score sizes are t-values.** They scale with replicates and effect sizes; comparisons with n = 8 per group give larger
scores than those with n = 4. Compare ranks within a comparison, not raw scores across comparisons.

**decoupleR ulm is slow per column in R** (~18 s for CollecTRI on ~33k genes); 80+ columns take ~20 min - keep the job's
time limit at 1 h, do not move it to the sandbox to "speed it up".

**A target-only line is not the ulm fit.** ulm regresses ALL tested genes on the weights (non-targets = 0). A regulon
whose activated and repressed targets are both below the background gets a strongly negative score although a line
through the targets alone is flat (GSE140291 comp_1: Jun, Rela, Nfkb1, scores about -13). Always draw the background at 0
(pass `background =` to `tf_target_scatter()`) and say in the text when a score is carried by the regulon level rather
than the sign pattern - with curated collections this usually means "the TF's (stromal / immune) target genes are
expressed in the other fraction".

**jsonlite drops names of named vectors.** `write_json(c(a = 1, b = 2), auto_unbox = TRUE)` writes `[1, 2]`; compute counts
in the chapter from the tables (as the template does), or wrap named vectors in `as.list()`.

**`heatmap_samples()` sets `row_names_gp` itself** - passing it again stops ComplexHeatmap ("matched by multiple actual
arguments").

**Shared targets inflate families.** AP1 members, Klf / Sp, Nr and Sox families share targets; their scores co-vary.

**DoRothEA disagreement at near-zero scores is noise.** Judge agreement on rho and on `both_sig_opposite`, not on every
discordant non-significant TF.

**No log2FC cut-offs (project rule).** Not on inputs, not on targets in the plots, not on the TF's own change.

## Safety

- Writes only under `workdir/<book>/` and the book folder; the DE outputs and the raw resource cache are read-only.
- No old results: inputs are this project's DE tables and VST; regulons only from the decoupler cache; the UniProt map
  from the Ensembl release of the counts, fetched by this module's Slurm job.
- Every score is labelled inferred, with resource, method and n targets.

### Checklist

- [ ] Decoupler fetch done; UniProt map fetched by the Slurm job (provenance JSON present, release = counts' release).
- [ ] Regulon preparation log reported (accessions translated / dropped, duplicates collapsed, sign conflicts dropped).
- [ ] CollecTRI ulm for all Wald comparisons (no LRTs) and all samples; DoRothEA A-C the same; minsize 5; BH within column.
- [ ] Significant TFs per comparison reported for every comparison, including those with none.
- [ ] DoRothEA agreement per comparison (rho, concordance) in the chapter.
- [ ] Own-expression check table and flags in the chapter.
- [ ] Figures: top-25 bars, comparison x TF heatmap, sample heatmaps all / neuron / glia, target plots (top TFs + TFs of
      interest), CollecTRI vs DoRothEA scatter; padj < 0.05 only, no fold-change lines.
- [ ] TF names link to the bioLOGIC gene view; Excel downloads carry `url_gene_view`.
- [ ] Caveats section (curated-collection bias, mouse translation, nuclear RNA, shared targets, inferred not measured).

## Agent Boundary

The agent instantiates the runners and the chapter, submits and polls the Slurm jobs and reads results back. The UniProt
map fetch, the activity computation and the render happen in Slurm jobs only.

## Integration with Bio Orchestrator

Chaining partners: `bulkRNAseq-programs-decoupler` (infrastructure, required first), `bulkRNAseq-programs-PROGENy-signaling`
(sister chapter), `bulkRNAseq-main-deseq2-analysis` (inputs), `bulkRNAseq-main-analysis-report-book`,
`general-figure-and-sample-styles-skill`, `general-html-report-style`, `general-hpc-connection-skill`,
`bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps` (neuron / glia heatmap rule, GSE140291).

## Maintenance

Review when decoupleR changes `run_ulm()` / `get_collectri()` / `get_dorothea()`, when OmnipathR fixes the accession
leftovers of the orthology translation (then the translation step should find nothing to translate - keep it as a
check), when the counts move to another Ensembl release (re-fetch the UniProt map), or when the resource cache is
refreshed.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Müller-Dott S et al. (2023) Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res* 51:10934. doi:10.1093/nar/gkad841
- Garcia-Alonso L et al. (2019) Benchmark and integration of resources for the estimation of human transcription factor activities. *Genome Res* 29:1363. doi:10.1101/gr.240663.118
- Badia-i-Mompel P et al. (2022) decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinformatics Advances* 2:vbac016. doi:10.1093/bioadv/vbac016
- Türei D et al. (2021) Integrated intra- and intercellular signaling knowledge for multicellular omics analysis. *Mol Syst Biol* 17:e9923. doi:10.15252/msb.20209923

---
name: bulkRNAseq-programs-decoupler
description: "Shared infrastructure for inferring signalling-pathway (PROGENy) and transcription-factor (CollecTRI, DoRothEA) activity from bulk RNA-seq results with decoupleR: fetching the prior-knowledge resources once for the right organism and caching them with a provenance record, matching resource gene symbols to the annotation of the counts, the expressed gene universe and the target-coverage / minsize report, the two input builders (DESeq2 Wald statistic per comparison; gene-centred VST per sample), the method policy (ulm, mlm, consensus), multiple testing and how to report a signed, inferred activity score; plus the module renv, the Slurm runners and the Quarto book + rpy2 notebook scaffold. The resource-specific rules live in bulkRNAseq-programs-PROGENy-signaling and bulkRNAseq-programs-CollecTRI-DoRothEA."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, decoupler, progeny, collectri, dorothea, omnipath, pathway-activity, tf-activity, footprint]
  dependencies: {python: ">=3.10", packages: []}
  openclaw:
    requires: {bins: [Rscript, sbatch]}
    always: false
    os: [linux]
    trigger_keywords: [decoupleR, PROGENy, CollecTRI, DoRothEA, OmniPath, pathway activity, TF activity, transcription factor activity, footprint, ulm, mlm]
---

# Pathway and TF activity with decoupleR: shared infrastructure

You are **bulkRNAseq-programs-decoupler**. Your role is to give every pathway / TF activity analysis the same
foundations: one cached, documented copy of the prior knowledge; one gene universe; two well-defined inputs; one
method and multiple-testing policy; one way of saying what an activity score means. The resource modules
(`bulkRNAseq-programs-PROGENy-signaling`, `bulkRNAseq-programs-CollecTRI-DoRothEA`) build their chapters on it.

> **Cluster first (house rule):** ALL compute of this module runs as Slurm jobs on the institute cluster
> (account and partition from `general-hpc-connection-skill`) - including the **resource download and caching**
> and the **renv build**. Runners: `scripts/setup_renv_module.sh` (module renv), then
> `scripts/run_fetch_resources.sh` (fetch once + provenance + coverage), and at the very end
> `scripts/run_cleanup_omnipath_cache.sh` (removal of the raw OmniPath downloads); the activity jobs of the two resource
> modules read the cache only. The project copies of the runners live in `<repo>/scripts_slurm/`
> (`setup_renv_programs_<project_id>.sh`, `fetch_programs_resources_<project_id>.sh`,
> `cleanup_omnipath_cache_<project_id>.sh`). The sandbox / login node
> only edits files, submits and polls jobs, and reads results back.


> **Mouse regulons may still carry UniProt accessions (found 2026-12-13).** OmnipathR's mouse translation of
> CollecTRI / DoRothEA leaves some sources and targets as UniProt accessions instead of gene symbols (here CollecTRI
> 228/1114 sources, DoRothEA 77/399; Ahr only as `Q3U5D9`). The cached resource and `resource_coverage.tsv` describe
> the untranslated networks. `bulkRNAseq-programs-CollecTRI-DoRothEA` translates them with the Ensembl xref table of
> the counts' annotation release (unique mappings only, raw cache untouched) and writes its own `regulon_coverage.tsv`;
> report that table, not the raw coverage, for TF numbers. Check every new resource for accession-named entries
> and ask the analyst before translating. PROGENy has no accession entries.

## Trigger

Fire when a pathway or TF activity analysis is planned or run on bulk RNA-seq results, when the decoupleR
resources must be (re)fetched, or when an activity book / notebook is set up.

Do NOT fire for gene-set enrichment against the viewer's categories (`bulkRNAseq-main-category-enrichment`) or for
the differential expression itself (`bulkRNAseq-main-deseq2-analysis`). Run order: **after** the DE analysis, in
its own book (`analysis/<nn>_pathway_tf_activity/`).

## Why This Exists

Without it: each run pulls PROGENy / CollecTRI from OmniPath again (a moving target), for the default organism
(human) by accident, scores sources with two expressed targets, feeds fold changes of significant genes only,
adjusts p-values across everything at once, and writes "TF X is activated" as if it had been measured.

With it: resources fetched once for the right organism, cached with package versions, access date and md5;
coverage reported per source with the minsize drop counted; the whole tested gene set as input; BH within each
comparison / sample; scores reported as signed, inferred activities.

## Core Capabilities

1. Resource retrieval and cache (`dcp_get_resources()`, modes `fetch` / `cache` / `refresh`) with a provenance JSON
   (`dcp_write_provenance()`).
2. Network cleaning (`dcp_clean_network()`): missing values, duplicated source-target pairs, sign conflicts.
3. Gene universe and target coverage (`dcp_coverage()`), minsize report.
4. Input builders: `dcp_stat_matrix()` (Wald statistic, genes x comparisons), `dcp_vst_centred()` (VST centred
   per gene, genes x samples).
5. Activity runner `dcp_run()` (ulm / mlm column by column, BH within column and method, long table) and
   `dcp_wide()`.
6. Module renv, Slurm runners, Quarto book + rpy2 notebook scaffold (`templates/`).

## Input Formats

| input | file | required columns |
|---|---|---|
| DE table, one per comparison | `workdir/<de_book>/dge/<project_id>.<comparisonID>.dge.tsv` | `gene_id`, `gene_name`, `baseMean`, `stat` |
| VST matrix | `workdir/<de_book>/vst.tsv` | `gene_id`, `gene_name`, one column per `sample.id` |
| model table | `design/model.table.txt` | `comparisonID`, `comparison`, `test`, `type` (Wald `DGE` rows only; no LRTs) |
| design table | `design/design.table.txt` | `sample.id`, `sample.group`, `sample.group_color` |
| annotation symbols | `data/rsem.count.txt` | `gene_name` (all annotated genes; for "symbol exists in the annotation") |

## Workflow

1. **renv** (once per book): submit `scripts_slurm/setup_renv_programs_<id>.sh`. It installs decoupleR, OmnipathR
   and the house-helper packages into `analysis/<book>/renv/library/R-4.5/x86_64-pc-linux-gnu` as symlinks into
   the shared renv cache, Bioconductor 3.22, and snapshots `analysis/<book>/renv.lock` (same pattern as the other
   books; `renv/library/` is git-ignored, `renv.lock` is committed).
2. **Fetch once**: submit `scripts_slurm/fetch_programs_resources_<id>.sh` (`MODE=fetch`). It fetches only
   resources that are not cached yet, writes the TSVs, the provenance JSON, the coverage tables, and runs a smoke
   test of the activity wrapper (printed only, nothing written).
3. **Every later run** (activity jobs, book, notebook) uses `mode = "cache"`: a missing cache stops the run; it
   never fetches.
4. **Refresh** only on purpose (new OmniPath release, organism change): `MODE=refresh` moves the current cache
   to `resources/archive_<timestamp>/` and fetches again. Say in the report that the resources changed and
   re-run every activity job.
5. The resource modules compute activities with `dcp_run()` into `workdir/<book>/activity/` and add chapters.
6. **Last step - clean up the raw OmniPath downloads** once the module is complete (book rendered,
   `check_report` PASSED, published): `sbatch --export=ALL,PUBLISHED=yes,DRY_RUN=0 scripts_slurm/cleanup_omnipath_cache_<id>.sh`
   (module script `scripts/cleanup_omnipath_cache.sh`, runner `scripts/run_cleanup_omnipath_cache.sh`). Without
   `DRY_RUN=0` it only lists the candidates with their sizes. It checks the three gates (rendered main page,
   `workdir/<book>/check_report.json` without FAIL / ERROR, `PUBLISHED=yes`) and stops (exit 3, nothing deleted)
   if one fails. It deletes only inside `workdir/<book>/omnipath_cache/`: the OmnipathR download cache
   (`cache/`) and any other file at or above `THRESHOLD_MB` (default 50). It refuses symlinks and every path whose
   real path is outside that folder. It **keeps `workdir/<book>/resources/`** (the resource TSVs, provenance JSON
   and coverage tables the book used) and appends what it removed (date, action, bytes, path) to
   `workdir/<book>/omnipath_cache_cleanup.log`. After the cleanup, `MODE=cache` runs still work; only a
   `MODE=refresh` downloads again.

### Where downloads go (never `~`)

Every job that loads OmnipathR redirects all of its downloads, configuration and logs into
`workdir/<book>/omnipath_cache/`. In R this is `options(omnipathr.cachedir =, omnipathr.logdir =)` plus
`OmnipathR::omnipath_set_cachedir()`, with an assertion that the cache dir is inside that folder. In the runner,
singularity gets `XDG_CACHE_HOME` / `XDG_CONFIG_HOME` / `XDG_DATA_HOME` and `R_USER_CACHE_DIR` /
`R_USER_CONFIG_DIR` / `R_USER_DATA_DIR` pointing to subfolders there, plus `--pwd` set to it. `HOME` cannot be
overridden with `--env` in singularity 3.6; the XDG / R_USER variables are the route.

## Algorithm / Methodology

### Resources (organism!)

| resource | call (mouse) | edge weight (`.mor`) |
|---|---|---|
| PROGENy | `decoupleR::get_progeny(organism = 'mouse', top = 500)` | `weight` (signed, continuous) |
| CollecTRI | `decoupleR::get_collectri(organism = 'mouse', split_complexes = FALSE)` | `mor` (+1 / -1) |
| DoRothEA | `decoupleR::get_dorothea(organism = 'mouse', levels = c('A','B','C'))` | `mor` (+1 / -1), `confidence` |

The default organism of all three calls is **human**; always pass `organism`. `split_complexes = FALSE` keeps
complexes (e.g. AP1, NFKB) as one source - say so where a complex appears in a table.

### Cache and provenance

`workdir/<book>/resources/`: one TSV per resource (as returned, never edited), `resource_provenance.json`
(R / Bioconductor / decoupleR / OmnipathR versions, OmniPath server, per resource: call, fetch time, Slurm job,
md5, n edges / sources / targets, sign distribution, DoRothEA edges per confidence, duplicated pairs, coverage
summary). The md5 is checked against the record on every later write; a mismatch is a warning to investigate.

### Cleaning

Edges with an empty source / target or a non-finite weight are dropped. Duplicated source-target pairs (the
human-to-mouse orthology mapping creates them) are collapsed to their mean weight when the signs agree and
**dropped when the signs conflict**. The counts go into the provenance and the report.

### Gene universe and coverage

- Resource targets are matched **case-sensitively** to the `gene_name` of the annotation used by the counts
  (e.g. Ensembl GRCm39 release 105). No case-folding, no alias rescue: a target whose symbol
  is not in the annotation is reported (`n_in_annotation`), not repaired.
- **Universe** = genes of the DE fit after its count filter (the genes in `vst.tsv`), symbols de-duplicated.
- Per source: `n_targets`, `n_in_annotation`, `n_in_universe`, `frac_in_universe`, `passes_minsize`
  (`n_in_universe >= minsize`, **default 5**). Sources below minsize are not scored; report how many per resource
  (`sources_dropped_minsize.tsv`) and the range of sources passing per comparison.

### Inputs

- **Contrast level:** the DESeq2 **Wald statistic** (`stat`) per comparison. All tested genes enter, no padj or
  fold-change pre-filter. A gene not tested in a comparison (per-comparison fits) is `NA` there; `dcp_run()`
  scores each column on its own finite genes only, so it never enters as a zero.
- **Sample level:** VST, **centred per gene** across all samples (row mean subtracted, not scaled). A sample
  score is relative to the average sample of the whole design; it changes if samples are added or removed.
- **Duplicate symbols:** one row per symbol - the gene_id with the highest expression (`baseMean`, VST mean) is
  kept. Never choose by the statistic (that selects on the result). Counts in `input_gene_log.tsv`.

### Methods

| resource | primary | check |
|---|---|---|
| CollecTRI | **ulm** | DoRothEA A-C, ulm (robustness: same direction for the TFs in both) |
| PROGENy | **mlm** (pathways fitted jointly; shared genes not double-counted) | ulm (agreement of sign) |
| consensus | optional (`decoupleR::decouple(..., consensus_score = TRUE)`); never the only result | - |

Do not use enrichment-style methods (ORA) on these networks with a significance cut-off on the input genes -
that reintroduces a threshold the project forbids.

### Multiple testing and reporting

- BH **within each input column** (comparison or sample) and method: `padj = p.adjust(p_value, "BH")`.
- **padj < 0.05** (from the settings) is the only threshold; no score cut-off and no log2FC cut-off anywhere.
- Report the **signed score**: positive = targets move as predicted for an active factor (comparison `A_vs_B`:
  higher inferred activity in A; sample: higher than the average sample); negative = lower inferred activity.
- Activity is **inferred, not measured**: write "inferred activity of X is higher in A", never "X is activated".
  Name the resource and method with every score, and the number of targets used (`n_targets_used`).
- Sample-level p-values describe the fit within one sample; group statements come from the contrast-level scores.

## CLI Reference

| script | where | purpose |
|---|---|---|
| `scripts/setup_renv_module.sh` | Slurm (template; `@@...@@` placeholders) | module renv + `renv.lock` |
| `scripts/run_fetch_resources.sh` | Slurm (template; `MODE=fetch|cache|refresh`) | fetch once, cache, provenance, coverage |
| `scripts/fetch_resources.R` | inside the container (called by the runner) | the fetch / coverage driver (`DCP_*` environment) |
| `scripts/decoupler_helpers.R` | sourced by jobs, book and notebook | the `dcp_*` functions |
| `scripts/cleanup_omnipath_cache.sh` | Slurm (via `scripts/run_cleanup_omnipath_cache.sh`; `PUBLISHED=yes DRY_RUN=0 THRESHOLD_MB=50`) | last step: gated removal of the raw OmniPath cache, log |

Copy `decoupler_helpers.R` and `fetch_resources.R` into `analysis/<book>/R/` (every book ships its own copy) and
instantiate the runners into `scripts_slurm/` by replacing the placeholders.

## Example Queries

- "Set up the pathway / TF activity book for this project."
- "Fetch and cache the mouse PROGENy, CollecTRI and DoRothEA resources."
- "How many TFs pass the minsize in our expressed genes?"
- "What does a negative CollecTRI score in comp_3 mean?"

## Example Output

```text
progeny    sources 14 | pass minsize 14 in universe (0 dropped) | edges ...
collectri  sources ... | pass minsize ... in universe (... dropped) | ...
FETCH OK
```
Real records of a run: `examples/example.resource_provenance.json`, `examples/example.coverage_summary.tsv`.

## Output Structure

```text
analysis/<book>/                  _quarto.yml, _common.R, <Main>.qmd, <Main>.ipynb, R/, renv.lock, house style files
workdir/<book>/resources/
  progeny_<org>_top500.tsv  collectri_<org>.tsv  dorothea_<org>_ABC.tsv     as fetched
  resource_provenance.json                                                    versions, date, md5, counts, coverage summary
  resource_coverage.tsv  resource_coverage_by_comparison.tsv  sources_dropped_minsize.tsv  input_gene_log.tsv
workdir/<book>/omnipath_cache/    raw OmnipathR downloads, cache index, XDG dirs, logs - DELETED by the cleanup step
workdir/<book>/omnipath_cache_cleanup.log   what the cleanup removed (date, action, bytes, path)
workdir/<book>/activity/          written by the resource modules
html_local/<book>/                rendered book (+ notebook html)
```

## Book and notebook scaffold

`templates/` holds `_quarto.yml.template`, `_common.R.template`, `index.qmd.template` (module overview, inputs,
methods, resource and coverage tables) and `notebook.ipynb.template` (house rpy2 notebook: setup cells 1-4 of
`general-reproducible-analysis-environment` unchanged, then `%%R` cells sourcing the book's `_common.R`). Copy the
house helpers `report_helpers.R`, `figure_style.R`, the style files and logos from an existing book of the project;
colours come from the project colour sheet via `sample_colors()`. Render and notebook runs are Slurm jobs
(`bulkRNAseq-main-analysis-report-book`); the notebook needs the project Jupyter venv
(`general-reproducible-analysis-environment`).

## Dependencies

R (container `r450.python310.ubuntu.22.04`, R 4.5, Bioconductor 3.22): decoupleR, OmnipathR, data.table, dplyr,
tidyr, tibble, jsonlite, yaml, ggplot2, patchwork, scales, ggrepel, DT, openxlsx, htmltools, base64enc, knitr,
rmarkdown, ComplexHeatmap, circlize, IRkernel. Network access from the compute node for the fetch job only.

## Gotchas

**Resource download: no sandbox / login-node fallback.** The fetch runs as a Slurm job on a compute node. If the
compute nodes cannot reach OmniPath, do NOT fetch in the sandbox, on the login node or anywhere else and copy the
files in: stop that step and **ask the analyst**. Test first with a minimal Slurm job (`curl -s -o /dev/null -w
'%{http_code}' https://omnipathdb.org/queries`).

**Mouse resources are derived from human.** PROGENy footprints and CollecTRI / DoRothEA regulons were built on
human data; the mouse versions are orthology translations done by OmnipathR. One-to-many orthologues create
duplicated edges (cleaned, counted), human-only genes vanish, and mouse-specific regulation is absent. Say so in
the methods; a missing mouse TF is not evidence that it is inactive.

**Default organism is human.** Calling `get_collectri()` without `organism = 'mouse'` returns human symbols that
match almost nothing (`Stat3` vs `STAT3`) - a near-zero coverage table is the signature.

**Gene symbol duplicates.** Several Ensembl gene_ids can share a symbol; decoupleR needs unique row names. Keep
the most expressed gene_id, never the one with the biggest statistic.

**Sign conventions.** `mor = -1` means the TF represses that target; a TF with mostly repressed targets gets a
positive score when those targets go *down*. A negative score means lower inferred activity, not "repressor".
For a comparison `A_vs_B` the sign follows the DE statistic (A relative to B) - check the direction of the
comparison name before writing a sentence.

**No log2FC cut-offs (project rule).** No fold-change filter on the inputs, no score cut-off, no |log2FC| lines;
padj < 0.05 from BH within each column is the only threshold.

**Moving target.** OmniPath content changes between releases; re-fetching silently changes results. Only
`MODE=refresh` re-fetches, and the old cache is archived next to the new one.

**OmnipathR writes a cache and a log** into `~` / the working directory by default. The runner and
`fetch_resources.R` point both into `workdir/<book>/omnipath_cache/`, which is removed by the cleanup step. Never
put anything the book needs there.

**OmnipathR 3.18.4 (Bioconductor 3.22) cannot fetch any non-human resource** (found 2026-12-13). The OMA species
file it parses now has `#` comment lines and an extra GTDB column, so the organism table has no `ncbi_tax_id`. As a
result `ensembl_name('mouse')` fails, and `get_collectri` / `get_dorothea(organism = 'mouse')` stop with "argument
is of length zero"; `get_progeny` fails with "Failed to download annotation resource". Passing the taxon ID
(10090) does not help, and human resources still work. The fix is upstream commit a7c05f9a87 (2026-09-30, "`oma_organisms`: robust to header changes", GitHub history of `R/oma.R`). The
renv runner therefore pins `saezlab/OmnipathR@2868244da3538b5ae31a04230967c9af7bd6d7f5` (master of 2026-11-26, v4.1.3; renv shows it as `2868244d`), which still exports every function decoupleR
2.16.0 calls (`OMNIPATHR_REF` overrides it). Remove the pin when the Bioconductor release carries the fix.

**singularity `--env` splits on commas**: pass the DoRothEA levels as `ABC`, not `A,B,C`.

## Safety

- Writes only under `workdir/<book>/` and the book folder; the DE outputs are read-only.
- No old results: inputs are this project's DE tables and VST; resources only from the cache this module wrote.
- Never claims a measured activity; every score is labelled inferred with resource and method.

### Checklist

- [ ] renv built as a Slurm job; `renv.lock` in the book folder; library entries are symlinks into the shared cache.
- [ ] Resources fetched by the Slurm fetch job (no sandbox / login-node fetch); `organism` set; provenance JSON present.
- [ ] Coverage table and minsize drop counts reported per resource.
- [ ] Inputs: Wald `stat` of all Wald comparisons (no LRTs) and gene-centred VST of all samples; no pre-filter.
- [ ] BH within each column and method; padj < 0.05 only; signed, inferred scores with resource, method, n targets.
- [ ] OmnipathR cache, config and logs redirected into `workdir/<book>/omnipath_cache/` (nothing written to `~`).
- [ ] Module complete -> `cleanup_omnipath_cache` run as a Slurm job (dry run reviewed first, then `DRY_RUN=0`,
      `PUBLISHED=yes`); `resources/` kept; `omnipath_cache_cleanup.log` written and quoted in the hand-over.

## Agent Boundary

The agent instantiates the scaffold, submits and polls the jobs and reads results back. Fetching, renv builds,
activity computation and rendering happen in Slurm jobs only.

## Integration with Bio Orchestrator

Chaining partners: `bulkRNAseq-main-deseq2-analysis` (inputs), `bulkRNAseq-programs-PROGENy-signaling`,
`bulkRNAseq-programs-CollecTRI-DoRothEA` (chapters), `bulkRNAseq-main-analysis-report-book`,
`general-reproducible-analysis-environment`, `general-hpc-connection-skill`, `general-html-report-style`,
`general-figure-and-sample-styles-skill`.

## Maintenance

Review when decoupleR / OmnipathR change major version (function names and arguments of `get_*` / `run_*` have
changed before), when OmniPath releases new resources, or when the Bioconductor release of the container changes.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Badia-i-Mompel P et al. (2022) decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinformatics Advances* 2:vbac016. doi:10.1093/bioadv/vbac016
- Schubert M et al. (2018) Perturbation-response genes reveal signaling footprints in cancer gene expression. *Nat Commun* 9:20. doi:10.1038/s41467-017-02391-6
- Müller-Dott S et al. (2023) Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res* 51:10934. doi:10.1093/nar/gkad841
- Garcia-Alonso L et al. (2019) Benchmark and integration of resources for the estimation of human transcription factor activities. *Genome Res* 29:1363. doi:10.1101/gr.240663.118
- Türei D et al. (2021) Integrated intra- and intercellular signaling knowledge for multicellular omics analysis. *Mol Syst Biol* 17:e9923. doi:10.15252/msb.20209923

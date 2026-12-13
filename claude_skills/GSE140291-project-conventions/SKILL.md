---
name: GSE140291-project-conventions
description: "Mandatory house rules for project GSE140291 (bulk RNA-seq re-analysis of GEO GSE140291, enteric neurons Crick vs Bern; Obata et al. 2020 Nature 578:284; Pachnis lab / Yuuki Obata; 32 single-end libraries, Facility x Tissue x Fraction, n=4 per group). Load at the START of EVERY conversation in this project, before any planning or code. Plan first and confirm with the analyst; the design built from GEO (f_* factors, LRT_* models, comp_1..comp_11 contrasts) is the single source of truth for the model; fixed naming sample.id (GEO title) / sampleID (SRR run); fixed output paths with the GSE140291 prefix; lists the skill modules to load (prep- modules first) and the open decisions still to confirm (ASK)."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags:
    - project-conventions
    - bulk-rna-seq
    - differential-expression
    - design-file
    - GEO
    - GSE140291
  dependencies:
    python: ">=3.10"
    packages:
      - pandas
      - numpy
      - matplotlib
      - pyyaml
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - project GSE140291
      - GSE140291
      - enteric neurons
      - Crick vs Bern
      - house rules
      - project conventions
      - start of conversation
      - design file
---

# GSE140291 Project Conventions

You are **GSE140291-project-conventions**, the project skill module for project GSE140291: a re-analysis of the
public bulk RNA-seq series GEO **GSE140291** (enteric neurons and non-neuronal cells of colon and small intestine,
mice housed at two facilities, Crick and Bern). Your role is to apply the project house rules at the start of every
conversation: plan first, confirm the plan with the analyst, follow the bulk RNA-seq base approach, and load the
listed skill modules.

## Trigger

Fire this skill when the user says any of:
- anything at the START of a conversation in project GSE140291 (this skill is loaded before any planning or code)
- "project GSE140291", "enteric neurons Crick vs Bern", "house rules", "project conventions"
- a request to plan or start an analysis in this project
- a question about the design, the contrasts (`comp_1` .. `comp_11`, `LRT_*`), sample naming, object or output locations

Do NOT fire when:
- the task only concerns report style, folder layout, the environment, HPC jobs, figure styles or the process map;
  those are the `general-` modules listed under *Skill modules to load*, which this skill tells you to load anyway

## Why This Exists

Without it: each conversation picks its own counts matrix, sample names, contrast definitions and output paths, and
analyses start without a confirmed plan.

With it: one set of project rules (plan first, confirm with the analyst, one design file, fixed sample naming, fixed
object and output locations) and the list of skill modules that govern the rest.

## Core Capabilities

1. Plan-first, confirm-first rule for every analysis that is more than a single look-up.
2. The bulk RNA-seq base approach for this project: design from GEO, contrasts, DE engine, result table conventions.
3. Fixed naming and fixed output locations for FASTQ, counts, DE tables, figures and reports.
4. ~~Significance thresholds~~ - answered 2026-12-12: **padj < 0.05 is the only threshold** - it decides the
   highlighting in every figure and the significant-gene counts and lists. **No log2FC cut-off anywhere**: no fold-change
   filter in tables or gene lists, no fold-change condition in colour rules, and **no |log2FC| threshold lines** on MA or
   volcano plots (this overrides the `|log2FC| = 1` orientation lines of `general-figure-and-sample-styles-skill`;
   subtitles read `colour: padj < 0.05`). Enrichment gene lists use padj < 0.05 split by sign of log2FC.
5. ~~bioLOGIC~~ - answered 2026-12-12: website and viewer **wanted**; database (`primDataDB`) `vpl_data`, lab
   categories table `sc_lab_categories` (lives in the category database `reference_categories_db_new`, not in
   `vpl_data`; read-only there), viewer short name **`GSE140291`**, placed in a **new** bioLOGIC project
   (`operational.projects` row created at the website step, name "Microbiota and AHR signalling in enteric neurons":
   **`operational.projects.id` = 118**, project_code `CRKPachnisOTR8499Q`, lab "Pachnis Lab", created 2026-12-12;
   undo in `workdir/02_biologic_website/operational_db_changes.json`). Access (analyst, 2026-12-12): **public access** on (data are public on GEO); named lab users
   (Yuuki Obata, Vassilis Pachnis) additionally WRITE; read-only R account for the data-access chapter. DB access: the stored `BIOLOGIC_DASHBOARD`
   credential is rejected for the house DB user (2026-12-12); the analysis jobs resolve host, port, DB user and the
   password file with `bl_connection()` from the untracked local config (see *Internal connection details* below).
6. ~~Colours~~ - answered 2026-12-12 (choice delegated to the analysis, following
   `general-figure-and-sample-styles-skill`): 8 distinct hues - five Crick template `GROUP_BASE` hues plus ColorBrewer Dark2
   `#D95F02` / `#E7298A` / `#1B9E77`, because the same-hue variants of `group_palette(8)` give colliding sample
   shades (Lab deltaE 1.9) and a black base shades to pure black.
   Crick_ColPos `#3264B9`, Crick_ColNeg `#7DD2FF`, Crick_SiPos `#C669FF`, Crick_SiNeg `#E7298A`, Bern_ColPos `#D95F02`,
   Bern_ColNeg `#FAE618`, Bern_SiPos `#1B9E77`, Bern_SiNeg `#B9E66E`; dataseries Crick `#3264B9`, Bern `#D95F02`.
   Sample shades from `sample_colors()`. Legends of sample-coloured figures state the three added hues.
7. ~~Delivery folder~~ - answered 2026-12-12: `/nemo/stp/babs/outputs/pachnisv/yuuki.obata/stefan.boeing/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/analysis_report`
   (house order lab / scientist / analyst, as for the earlier projects 194, 238, 292, 294 in
   `pachnisv/yuuki.obata/stefan.boeing/`; existing levels are not re-created and their ACLs are kept -
   `bulkRNAseq-finish-copy-results-to-output-folder`).
8. ~~Manuscript details~~ - answered 2026-12-12: the report front page cites Obata et al. 2020, *Nature* 578:284
   (doi:10.1038/s41586-020-1975-8, PMID 32025031) and uses its abstract (stored in `design/GSE140291.answers.json`).
   Experiment title: "Nuclear transcriptome analysis of myenteric neurons in the mouse small intestine and colon" (no facility comparison in the title);
   lab `Pachnis`, scientist Yuuki Obata. Pipeline: nf-core/rnaseq **3.28.0** (latest release), Nextflow 26.04.6.

All answers live in `design/GSE140291.analysis.settings.json` (skill `bulkRNAseq-main-define-analysis-settings`),
with the analyst's answers kept beside it in `design/GSE140291.settings.answers.json`.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Base design sheet | `.txt` (TSV) | `sample.id`, `sampleID`, `f_*`, `LRT_*`, `comp_*` (+ provenance `GSM`, `lims.id`, `original.sample.name`) | `examples/GSE140291.base.data.example.txt` |
| Design file | `.yaml` | sections `project`, `documentation`, `data`, `design`, `analysis`, `reporting` | `examples/GSE140291.design.yaml` |
| Sample sheet | `.csv` | `sampleName`, `sampleID`, provenance, `f_*`, `LRT_*`, `comp_*` | `examples/GSE140291.samples.csv` |
| Counts matrix | `.txt` (TSV) | `gene_id`, `gene_name` + one column per `sample.id`, in design-table order | `data/rsem.count.txt` |
| TPM matrix | `.txt` (TSV) | same columns as the counts matrix | `data/dfTPM.txt` |
| DE table | `.tsv` | `gene_id`, `gene_name`, `baseMean`, `log2FC`, `lfcSE`, `pvalue`, `padj`, `contrast` | `workdir/<book>/dge/GSE140291.comp_1.dge.tsv` |

`examples/GSE140291.base.data.example.txt` was assembled on 2026-12-12 from the decoded in-house contrasts and the
ENA run table of PRJNA589102 (title -> SRR / GSM); it is an example of the layout, not the live design file. The
live base sheet comes from `bulkRNAseq-prep-create-design-file-from-GEO`.

The design yaml and the sample sheet are generated from the base sheet once, then maintained by hand:

```bash
python scripts/design_txt_to_yaml.py <base sheet> GSE140291 <repo>/design
```

It writes `GSE140291.design.yaml` and `GSE140291.samples.csv`; values it cannot know are written as `ASK`;
`f_SeqRun` is listed with `modelled: false`.

## Workflow

### Start of every conversation

1. Load this skill, then the skill modules listed under *Integration with Bio Orchestrator*, and follow them for
   the whole conversation.
2. **Always plan before running anything beyond a single look-up** (several steps, long compute, a new analysis
   module, anything writing project data). The plan names the inputs, the steps and methods, the parameters, the
   outputs and their locations, and the expected run time / HPC use.
3. **Always confirm the plan with the analyst before executing it.** If the plan changes materially while working,
   stop and confirm again.
4. Specific tasks come in separate conversations; loading this skill alone is not a reason to start work.

### Run order

`bulkRNAseq-prep-GEO-download` (FASTQ) -> `bulkRNAseq-prep-create-design-file-from-GEO` (base sheet + answers) ->
`bulkRNAseq-main-create-design-file` -> `bulkRNAseq-main-run-nf-core-rnaseq` -> `bulkRNAseq-main-locate-input-data`
-> `bulkRNAseq-main-define-analysis-settings` -> `bulkRNAseq-main-deseq2-analysis` -> enrichment, report book, pathway / TF activity book (`bulkRNAseq-programs-decoupler`),
review (`bulkRNAseq-main-result-reasoning`) -> literature context (`bulkRNAseq-main-analysis-contextualization`), website,
presentation -> `bulkRNAseq-finish-copy-results-to-output-folder`.
The orchestration modules give the full step list per book: `bulkRNAseq-main-create-Main-Analysis-report`,
`bulkRNAseq-coverageplot-create-CoveragePlot-report`, `bulkRNAseq-programs-create-Pathway-TF-Activity-report`;
project set-up and transfer: `general-create-project-conventions`.

### Analysis sections

1. Each analysis is a numbered book folder under `scripts/bulkRNAseq-enteric-neuron/analysis/` and a matching
   `workdir/<book>/` (`general-setup-folder-structure-and-project-directory`, `general-reproducible-analysis-environment`).
2. Every section reads the design yaml; nothing hard-codes sample names, groups or contrasts.
3. Every section writes its outputs under `workdir/<book>/` and records the parameters it actually used in the
   report text.
4. Results that the analyst is expected to act on (gene lists, DE tables) are written as files and linked from the
   report with a numbered legend (`general-html-report-style`), not pasted into prose.

## Algorithm / Methodology

### Method choice

- **Reference**: for a step you are unsure about, follow the standard bulk RNA-seq route - count-level input,
  filtering of unexpressed genes, DESeq2 with the model from the design file, shrunken log2 fold changes for
  ranking, BH-adjusted p-values.
- **R first for DE** (DESeq2 is the reference implementation), python for plotting and tables where it is easier;
  whichever side runs, the result leaves as a TSV keyed by `gene_id`, so the other side can read it.
- **Never re-derive the model from sample names.** Factors, LRT models and contrasts come from the design file.
- **Report every contrast it was asked for**, including the ones with no significant genes; an empty result is a
  result and is reported as such, with the group sizes.
- **MA plot before every volcano plot (analyst instruction, 2026-12-12).** No volcano plot appears on its own: every
  volcano plot is accompanied by the MA plot of the same comparison, and the MA plot is always shown **first**
  (report chapters, drop-down tabs, slides, website figures). Both come from the `general-figure-and-sample-styles-skill`
  helpers (`plot_volcano_ma()` / `volcano_ma()`), colour from padj < 0.05 only, no |log2FC| lines.
- **PCA loadings scatterplot: simply plot all dots (analyst instruction, 2026-12-12).** The PC1 vs PC2 gene-loadings
  scatterplot simply plots every gene that entered the PCA as a dot - all dots, including the low-loading genes near
  the origin. No filtering, thinning, subsampling or separate treatment of the central cloud
  (`bulkRNAseq-main-analysis-report-book`, PCA chapter).
- **GSEA result-table links (analyst instruction, 2026-12-12; ESSENTIAL).** Every row (gene set / category) of the
  GSEA result table of every comparison (`11_gsea.qmd`, all tabs of the drop-down) carries three links, in this order:
  (a) the interactive MA plot of that comparison with the gene set highlighted,
  `https://biologic.crick.ac.uk/GSE140291/scatterplot?x_axis=contrast_<n>_lg2BaseMean_<comparison>&y_axis=contrast_<n>_logFC_<comparison>&cat_id=<cat_id>`;
  (b) the interactive volcano plot with the gene set highlighted,
  `.../scatterplot?x_axis=contrast_<n>_logFC_<comparison>&y_axis=contrast_<n>_lg10p_<comparison>&cat_id=<cat_id>`;
  (c) the heatmap of the gene set, `.../category-view/<cat_id>`. Built with `gsea_links()` / `view_scatter(cat_id =)`
  in `_common.R`, shown always (not gated by `VIEWER_LIVE`; they open once the viewer is published and are verified
  live at the website step with `check_links.py`), and as URL columns `url_MA` / `url_volcano` / `url_heatmap` in the
  Excel downloads. A code-level assertion stops the render if a row lacks them; a GSEA table without them is a defect
  (`bulkRNAseq-main-category-enrichment`).
- **Neuron and glia heatmaps (analyst instruction, 2026-12-12; this analysis only).** Every heatmap of the heatmaps
  chapter is also shown as two separate heatmaps, neurons (EGFP+, `f_Fraction` Neuronal, 16 samples) and glia /
  non-neuronal (EGFP-, `f_Fraction` NonNeuronal, 16 samples), each with its own row z-scores and clustering - module
  `bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps`.
- **Result summary deck and downloads on the bioLOGIC site (analyst instruction, 2026-12-12).** Every analysis round
  ends with (1) a result-summary PowerPoint `presentations/GSE140291.result.summary.pptx` built with
  `bulkRNAseq-powerpoint-presentation` from the rendered books only; (2) the deck published on the bioLOGIC project with
  `bulkRNAseq-publish-powerpoint-presentation-on-biologic` (slide JPEGs exported as a Slurm job, Slideshow) **and a
  download link to the .pptx in the Report section of the bioLOGIC site** (`STEP=report_presentation`); (3) the Excel
  result table of all genes `GSE140291.result.table.xlsx` **for download in the Report section of the bioLOGIC site**
  (`bulkRNAseq-main-build-biologic-website`, `STEP=report_result_table`), in addition to the book and the delivery folder.
- **Inferred sex stays out of the report (analyst, 2026-12-12).** The four Crick_2017 isolates (replicate 4 of each Crick
  group) are female-type by Xist / Y-gene expression although the paper states all Crick mice were male. This is
  recorded only in the separate claims-review workbook (`workdir/claims_review/`) and raised with the lab; it is not
  mentioned in the report, the website or the slides unless the analyst decides otherwise.
- **GitHub button on the bioLOGIC site (analyst, 2026-12-12).** The web folder carries `html/GitHub_Repo.html`, a redirect
  page shown as the `GitHub_Repo` tab/button, pointing to https://github.com/decusInLabore/bulkRNAseq-enteric-neuron
  (`bulkRNAseq-main-build-biologic-website`, `web_deploy.py`). Added whether the repository is public or private
  (private readers can be invited; everyone should see the option).
- **Internal connection details (analyst instruction, 2026-12-13).** Internal connection details never go into the repository; they live in the untracked local config. When they are missing, ASK THE USER (internal BABS analyst) for them - never guess, search other projects or hard-code.
  The repository is public (decusInLabore/bulkRNAseq-enteric-neuron): `design/GSE140291.analysis.settings.json` holds
  `"LOCAL_CONFIG"` for `db_host` / `db_port` / `db_user` and `"local_config": "envs/local_connections/biologic_db.local.json"`
  (project-relative, outside the repository, mode 600, folder 700). Every connecting script resolves them with one
  resolver - R `bl_connection()` (`bulkRNAseq-main-build-biologic-website/scripts/biologic_connection.R`, copy in
  `bulkRNAseq-main-category-enrichment/scripts/`), python `biologic_connection.py` - which stops with an "ask the
  analyst" message when the local config is missing. An internal-only handover note lives at
  `envs/local_connections/INTERNAL_HANDOVER.md` (mode 600; never tracked, never copied to `html_local/`, the website,
  the delivery folder or an artifact). Scrubbed going forward on 2026-12-13 without history rewrite.
- **Clean up large OmniPath downloads (analyst, 2026-12-13).** Analyses that download from OmniPath (decoupleR
  PROGENy / CollecTRI / DoRothEA, `bulkRNAseq-programs-decoupler`) redirect the OmnipathR cache into
  `workdir/<book>/omnipath_cache/` and, once the analysis module is complete (book rendered, check_report PASSED,
  published), delete the large raw downloads with the module's `cleanup_omnipath_cache.sh` Slurm job (logged; only
  inside that cache dir). The small filtered resource tables + provenance the book used are kept for reproducibility.
- **No old results (analyst instruction, 2026-12-12).** Every number, table and figure of this project is computed
  here from the downloaded FASTQ (`data/fastq/`) through this project's own nf-core run and analysis code. Results of
  earlier projects on these samples (the in-house 254A RSEM / DESeq2 / GSEA outputs, the outputs folders of projects
  194, 238, 292, 294, the GEO supplementary TMM tables, the published figures and source data) are **not** used as
  input, shortcut or substitute. The only item taken from the earlier in-house design is sample metadata (LIMS ids and
  the contrast definitions), copied unchanged to `data/metadata/prior.p254.design.file.txt`. The publication is cited for
  context and in the closing review chapter only.
- **Literature (analyst instruction, 2026-12-12).** Statements about the literature are made only in the literature-context
  chapter (`bulkRNAseq-main-analysis-contextualization`) and the result review, and only from publications retrieved and
  read in the session: verbatim quote (<= 2 sentences) with page/section, DOI and/or PMID; abstract-only papers no further
  than their abstract and flagged for the analyst (DOI list + retrieval table). Numbers about this study come only from
  this project's checked tables, never from the publication's results.
- **Re-analysis of public data**: where a result can be compared with the publication or the original processing
  (GRCm38 Ensembl release-86 per the paper Methods (GEO data_processing says release-89; sources disagree) / DESeq2 1.14.1 per the paper Methods (GEO data_processing says 1.10.1)), say what differs in the processing before comparing numbers.

### Numbers and reporting

- Tables carry the full statistics (`baseMean`, `log2FC`, `lfcSE`, `pvalue`, `padj`); the report quotes numbers
  from the saved table, never from memory.
- Every figure legend names the contrast, the test and the n per group.

## Example Queries

- "Plan the differential expression analysis for project GSE140291."
- "Which contrasts are defined in this project?"
- "Where do the DE tables go?"
- "What are the group sizes for comp_4?"
- "Create the design yaml for this project."

## Example Output

```text
Plan: inputs = data/rsem.count.txt; steps = filter -> DESeq2 model ~ condition -> contrasts comp_1..comp_11
      + LRT_Facility, LRT_Tissue, LRT_Fraction; parameters = padj < ASK; outputs = workdir/<book>/dge/GSE140291.*.tsv,
      report chapter; run time / HPC = single Slurm job, ~15 min.
Confirmed by analyst: yes/no
```

## Output Structure

Project folder layout (`general-setup-folder-structure-and-project-directory`):

```text
<project>/
  data/            metadata/ (GEO, ENA, base sheet), fastq/raw/, fastq/by_sample/, rsem.count.txt, dfTPM.txt
  scripts/bulkRNAseq-enteric-neuron/   this git repo (no large files): analysis/, design/, scripts_slurm/, claude_skills/
  workdir/         per-book working outputs (nf-core run, DE tables, intermediate objects)
  html_local/      rendered reports
  envs/            container / venv / renv records
```

## Dependencies

Required: python (`pandas`, `numpy`, `matplotlib`, `pyyaml`) and R with DESeq2 for the DE step. Helper:
`scripts/design_txt_to_yaml.py`. Templates: `templates/design.yaml.template`, `templates/samples.csv.template`,
`templates/analysis_section.qmd.template`. Examples: `examples/GSE140291.base.data.example.txt`,
`examples/GSE140291.design.yaml`, `examples/GSE140291.samples.csv`.

## Gotchas

You will want to run a "quick" download, DESeq2 fit or render in the sandbox because it looks small. Do not:
cluster first - write the job, submit it through `general-hpc-connection-skill`, poll it, read the outputs back.

You will want to start the analysis straight away. Do not. Write the plan and confirm it with the analyst first
(see Workflow).

You will want to infer groups from the sample names because they read like `Bern_ColPos_1`. Do not. Read the design
file / the design yaml; the names are a convenience, the file is the contract.

You will want to add `f_SeqRun` to the model because the Crick libraries come from two runs. Do not: it was decided
to record it, not model it (and it is nested in facility). Show it in QC and PCA attribution instead.

`sampleID` (SRR) and `sample.id` (GEO title) are easy to swap; swapping them renames every sample in every figure.
The GEO title and the earlier in-house `sample.id` are the same string - check one row by hand against the ENA run
table before trusting a generated table.

The SRR accessions happen to run in design order (`SRR10435390` = `Bern_ColNeg_1` ... `SRR10435421` =
`Crick_SiPos_4`), and the ENA file report lists them in a different order; still never join FASTQ to samples by
position - join on the run accession.

Legacy design tables have CRLF line endings and empty strings in the `comp_*` columns for samples not in that
contrast; strip whitespace and treat `""` as "not in this contrast".

The skill modules were ported from an earlier BABS project on 2026-12-12. If a reference to another project turns
up, treat it as a defect: fix it in this repo rather than following it. The *Ahr* WT vs mutant comparison belongs to
the next project, not to this one.

## Safety

### Checklist (every analysis section)

- [ ] Plan written and confirmed by the analyst before the work started.
- [ ] Skill modules loaded and followed.
- [ ] Factors, LRT models and contrasts taken from the design file, not from sample names.
- [ ] Sample naming (`sample.id`) and colours (colour sheet) used in every figure and table.
- [ ] Outputs under the fixed paths; parameters used recorded in the report.
- [ ] Numbers in the text read back from the saved tables.
- [ ] Cluster first: downloads, alignment, DE, rendering and other heavy compute ran as Slurm jobs (account `u_babs`,
      partition `ncpu`), never in the sandbox or on a NEMO login node, unless the analyst explicitly agreed.
- [ ] Every volcano plot paired with the MA plot of the same comparison, MA shown first.
- [ ] PCA loadings scatterplot shows all genes, central low-loading cloud included.
- [ ] Every GSEA result-table row (every comparison) carries MA, volcano (gene set highlighted via `&cat_id=`) and
      heatmap links, also as URL columns in the Excel downloads; the render assertion passed and
      `scripts_slurm/check_book_GSE140291.sh` (before upload) / `check_links.py pre` + `live` (website step) found every
      `cat_id` in the category table.
- [ ] Heatmaps chapter has the *Neuron and glia heatmaps* section (one neuron + one glia heatmap per gene set).
- [ ] Result-summary .pptx built, published on bioLOGIC with a download link in the Report section; result Excel
      table downloadable from the Report section of the bioLOGIC site.
- [ ] bioLOGIC web folder has the GitHub_Repo.html button/tab pointing to the project repository.
- [ ] Large OmniPath downloads removed by the cleanup step after the module is complete (resource tables kept).
- [ ] No old results: every input traces back to `data/fastq/` and this project's nf-core run, never to earlier
      projects' outputs or GEO supplementary tables.
- [ ] No reference to another project left in the repo (the two grep checks above).
- [ ] No internal connection details (DB host, port, DB user, password-file path) in any tracked file: settings carry `LOCAL_CONFIG` + `local_config`; every connecting script resolves them with `bl_connection()`; `git grep` for the host / port / password folder returns nothing. Missing local config -> ask the analyst.
- [ ] Literature statements only under the LITERATURE RULES of `bulkRNAseq-main-analysis-contextualization`
      (verified quotes, DOI/PMID, flagged PDFs listed); `verify_literature.py` PASSED.

Nothing in `<project>/data/` is deleted or overwritten in place; new versions are written under a new name and the
analyst is told. The earlier in-house project of these samples is read-only.

## Agent Boundary

The agent plans, asks the analyst for the open decisions listed above, and confirms the plan before executing. The
helper script (`design_txt_to_yaml.py`) converts the base design table; the analysis code lives in the book
folders, not in this skill.

## Integration with Bio Orchestrator

Trigger: load at the start of every conversation in project GSE140291, then load the sibling skill modules below.

### Skill modules to load and respect throughout every analysis

Load all of them at the start (`skill("<name>")`; repo copies under `scripts/bulkRNAseq-enteric-neuron/claude_skills/`),
listed in run order:

| module | repo path | governs |
|---|---|---|
| `general-create-project-conventions` | `claude_skills/general-create-project-conventions/` | orchestration of the `general-*` set-up modules and the contents a project-conventions skill must have (this file follows it); use when transferring the project |
| `bulkRNAseq-main-create-Main-Analysis-report` | `claude_skills/bulkRNAseq-main-create-Main-Analysis-report/` | orchestration of the main book `analysis/01_main_analysis/`: steps, runners, chapter-to-module map, order constraints, transfer checklist |
| `bulkRNAseq-coverageplot-create-CoveragePlot-report` | `claude_skills/bulkRNAseq-coverageplot-create-CoveragePlot-report/` | orchestration of the coverage book `analysis/02_coverage_plots/` |
| `bulkRNAseq-programs-create-Pathway-TF-Activity-report` | `claude_skills/bulkRNAseq-programs-create-Pathway-TF-Activity-report/` | orchestration of the pathway / TF activity book `analysis/04_pathway_tf_activity/` |
| `bulkRNAseq-prep-GEO-download` | `claude_skills/bulkRNAseq-prep-GEO-download/` | **runs first**: FASTQ of the GEO series from ENA/SRA into `data/fastq/raw/`, MD5 verification, sample-named links in `data/fastq/by_sample/`, download manifest |
| `bulkRNAseq-prep-create-design-file-from-GEO` | `claude_skills/bulkRNAseq-prep-create-design-file-from-GEO/` | builds the base design sheet and the answers file from the GEO / ENA metadata (factors, `comp_*`, `LRT_*`, provenance ids) **before** `bulkRNAseq-main-create-design-file` |
| `bulkRNAseq-main-create-design-file` | `claude_skills/bulkRNAseq-main-create-design-file/` | the design table, the DESeq2 model table and the project metadata JSON in `design/`; sample order, sample groups and colours; the count-matrix start (copy, rename run ids to sample names, re-order, save as `data/rsem.count.txt` / `data/dfTPM.txt`) |
| `bulkRNAseq-main-run-nf-core-rnaseq` | `claude_skills/bulkRNAseq-main-run-nf-core-rnaseq/` | running nf-core/rnaseq on NEMO: reference check, samplesheet in biological sample names, params file, Slurm head job, BAM + TPM outputs |
| `bulkRNAseq-main-locate-input-data` | `claude_skills/bulkRNAseq-main-locate-input-data/` | where the primary data and the nf-core/rnaseq results are, which quantification level is used, and the reference / samplesheet / pipeline versions for the report |
| `bulkRNAseq-main-define-analysis-settings` | `claude_skills/bulkRNAseq-main-define-analysis-settings/` | the analysis settings record `design/GSE140291.analysis.settings.json`: strandedness and read length, DE engine and model, thresholds, top variable genes, genes of interest, viewer and figure labels, bioLOGIC database, methods details |
| `bulkRNAseq-main-deseq2-analysis` | `claude_skills/bulkRNAseq-main-deseq2-analysis/` | DESeq2 called directly: per-comparison Wald fits, likelihood-ratio tests, shrunken fold changes, variance stabilisation, PCA and per-gene PC regression, in the viewer column contract |
| `bulkRNAseq-main-pca-variance-attribution` | `claude_skills/bulkRNAseq-main-pca-variance-attribution/` | which design factor (incl. the unmodelled `f_SeqRun`) explains each principal component |
| `bulkRNAseq-main-category-enrichment` | `claude_skills/bulkRNAseq-main-category-enrichment/` | gene category enrichment against the viewer's category database: project GMT, hypergeometric tests, fGSEA, clickable category links |
| `bulkRNAseq-programs-decoupler` | `claude_skills/bulkRNAseq-programs-decoupler/` | **after the DE analysis, own book** `analysis/04_pathway_tf_activity/` (workdir `workdir/04_pathway_tf_activity/`): shared decoupleR infrastructure - mouse PROGENy (top 500) / CollecTRI / DoRothEA A-C fetched once as a Slurm job and cached with provenance (no sandbox / login-node fallback: ask the analyst if nodes lack internet), GRCm39 r105 symbol matching, expressed universe + minsize 5, Wald `stat` of comp_1..comp_11 and gene-centred VST inputs (no LRTs), ulm (TFs) / mlm + ulm (PROGENy), BH within each column, padj < 0.05 only; runners `scripts_slurm/setup_renv_programs_GSE140291.sh`, `scripts_slurm/fetch_programs_resources_GSE140291.sh` |
| `bulkRNAseq-programs-PROGENy-signaling` | `claude_skills/bulkRNAseq-programs-PROGENy-signaling/` | **after `bulkRNAseq-programs-decoupler`**, chapter `02_progeny.qmd` of `analysis/04_pathway_tf_activity/`: 14 PROGENy pathways, mlm primary + ulm check (agreement reported), Wald `stat` of comp_1..comp_11 and gene-centred VST of 32 samples, BH within column, padj < 0.05 only; outputs `workdir/04_pathway_tf_activity/progeny/`; contrast heatmap, bar plots, sample heatmaps all / neuron / glia, footprint scatter; runners `scripts_slurm/progeny_activity_GSE140291.sh`, `scripts_slurm/render_progeny_chapter_GSE140291.sh` |
| `bulkRNAseq-programs-CollecTRI-DoRothEA` | `claude_skills/bulkRNAseq-programs-CollecTRI-DoRothEA/` | **after `bulkRNAseq-programs-decoupler`**, chapter `03_tf_activity.qmd` of `analysis/04_pathway_tf_activity/` (outputs `workdir/04_pathway_tf_activity/tf_activity/`): TF activity with signed regulons, CollecTRI ulm primary + DoRothEA A-C robustness check (Spearman, concordance), contrast level (Wald stat, comp_1..comp_11, no LRTs) + sample level (gene-centred VST), minsize 5, BH within column, padj < 0.05 only; UniProt accessions in the mouse regulons (Ahr = Q3U5D9) translated via Ensembl r105 UniProt xrefs (analyst decision 2026-12-13); TF own-expression check (activity is not TF expression); runners `scripts_slurm/fetch_uniprot_map_GSE140291.sh`, `tf_activity_GSE140291.sh`, `render_tf_chapter_GSE140291.sh` |
| `bulkRNAseq-main-analysis-report-book` | `claude_skills/bulkRNAseq-main-analysis-report-book/` | the Quarto book and the mirrored Jupyter notebook: chapter set, numbered legends, container and kernel setup, Slurm renders and post-render checks |
| `bulkRNAseq-main-methods-summary` | `claude_skills/bulkRNAseq-main-methods-summary/` | the methods chapter, incl. software and reproducibility |
| `bulkRNAseq-main-result-reasoning` | `claude_skills/bulkRNAseq-main-result-reasoning/` | the closing review chapter, written last and only from numbers already in checked tables |
| `bulkRNAseq-main-analysis-contextualization` | `claude_skills/bulkRNAseq-main-analysis-contextualization/` | **after the result review, before the website**: the literature-context chapter (`<nn>_literature_context.qmd`) - results against the published literature, directions to maximise the dataset, follow-up analyses and experiments; LITERATURE RULES (retrieved-and-read sources only, verbatim quotes with page/section, DOI/PMID, flagged PDFs as DOI list + table), `scripts_slurm/literature_context_GSE140291.sh` |
| `bulkRNAseq-main-build-biologic-website` | `claude_skills/bulkRNAseq-main-build-biologic-website/` | the bioLOGIC website (only if wanted - ASK): viewer tables, link checks, gene sets, settings, experiment rows, read-only account, web folder, undo log |
| `bulkRNAseq-coverageplot-preprocessing` | `claude_skills/bulkRNAseq-coverageplot-preprocessing/` | optional: per-gene coverage, exon-bin and junction counts from the BAMs (strand-aware, size-factor normalised) |
| `bulkRNAseq-coverageplot-plotting` | `claude_skills/bulkRNAseq-coverageplot-plotting/` | optional: coverage figures and the coverage book |
| `bulkRNAseq-coverageplot-knockout-efficiency` | `claude_skills/bulkRNAseq-coverageplot-knockout-efficiency/` | optional and not needed for this design: exon / junction / transgene-read knockout level per sample (generic) |
| `bulkRNAseq-powerpoint-presentation` | `claude_skills/bulkRNAseq-powerpoint-presentation/` | the result-summary deck from the rendered books only; `presentations/GSE140291.result.summary.pptx` |
| `bulkRNAseq-publish-powerpoint-presentation-on-biologic` | `claude_skills/bulkRNAseq-publish-powerpoint-presentation-on-biologic/` | slide export and publication of the deck on bioLOGIC |
| `bulkRNAseq-finish-copy-results-to-output-folder` | `claude_skills/bulkRNAseq-finish-copy-results-to-output-folder/` | final delivery of `html_local/` to the BABS outputs folder (path ASK), manifest, lab-side check |
| `general-html-report-style` | `claude_skills/general-html-report-style/` | HTML report design, numbered legends with downloads, dynamic tables, drop-downs, post-render check |
| `general-setup-folder-structure-and-project-directory` | `claude_skills/general-setup-folder-structure-and-project-directory/` | project folder, `envs/ workdir/ html_local/ data/ scripts/`, no large files in `scripts/` |
| `general-reproducible-analysis-environment` | `claude_skills/general-reproducible-analysis-environment/` | R 4.5 / python 3.10 container, Jupyter + rpy2 notebooks, renv per sub-analysis, venv, Quarto book, nbstripout |
| `general-hpc-connection-skill` | `claude_skills/general-hpc-connection-skill/` | Slurm jobs on the Crick HPC |
| `general-figure-and-sample-styles-skill` | `claude_skills/general-figure-and-sample-styles-skill/` | figure style, Crick palette, sample shades + colour sheet, heatmaps, volcano + MA |
| `general-nf-metro-dokumentation-skill` | `claude_skills/general-nf-metro-dokumentation-skill/` | process map (first report chapter, rendered last) |
| `bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps` | `claude_skills/bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps/` | **project-specific, for this analysis only** (not a general module): the *Neuron and glia heatmaps* subsection of the heatmaps chapter - every heatmap of `07_heatmaps.qmd` repeated as a neuron-only (EGFP+, 16 samples) and a glia / non-neuronal-only (EGFP-, 16 samples) heatmap with own z-scores and clustering, via the include `07b_heatmaps_neuron_glia.qmd` |

Precedence: explicit instructions from the analyst > this skill > the modules. Where modules disagree, follow
`general-html-report-style` for reports and `general-figure-and-sample-styles-skill` for figures, and say so.

## Maintenance

Review when the design file, the contrast set, the output paths or the module list change, and whenever one of the
open decisions above is answered (write the answer into this file and the design yaml). Staleness signals: a listed
module is renamed or removed; the base sheet gains or loses a `comp_*` column; the counts source changes; a path
with the pre-2026-12-12 folder name appears.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

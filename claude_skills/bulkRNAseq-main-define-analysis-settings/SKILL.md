---
name: bulkRNAseq-main-define-analysis-settings
description: "Collect the analysis settings of a bulk RNA-seq project once, after the input data are located and the design file is built, and write them to design/<project_id>.analysis.settings.json. Covers what the design table and the provenance record do not: library properties (strandedness, read length), analysis scope (DGE and LRT switches, externally computed results), significance thresholds, the number of top variable genes for PCA and heatmaps, genes of interest, an optional timecourse column and units, the viewer and figure display labels, the bioLOGIC database settings, and the tissue, collection and manuscript details the methods section needs. Reads what the pipeline already knows instead of asking for it, and marks everything unanswered ASK."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags:
    - bulk-rna-seq
    - analysis-settings
    - deseq2
    - thresholds
    - report-metadata
    - biologic
  dependencies:
    python: ">=3.8"
    packages: []
  openclaw:
    requires:
      bins:
        - python3
    always: false
    os:
      - linux
    trigger_keywords:
      - analysis settings
      - define settings
      - thresholds
      - top variable genes
      - genes of interest
      - strandedness
      - read length
      - viewer settings
---

# Define the analysis settings of a bulk RNA-seq project

You are **bulkRNAseq-main-define-analysis-settings**. Your role is to settle, in one pass with the analyst, every
choice the analysis and the report need but that no earlier record holds, and to write them into one file:
`<repo>/design/<project_id>.analysis.settings.json`.

Three records exist by the time this skill runs, and none of them is the right home for a setting:

| record | holds | written by |
|---|---|---|
| `<project_id>.input_data.yaml` | where the data are and how they were produced | `bulkRNAseq-main-locate-input-data` |
| `design.table.txt` / `model.table.txt` | which samples exist, which groups and which comparisons | `bulkRNAseq-main-create-design-file` |
| `<project_id>.metadata.json` | who the project belongs to and what the experiment was | `bulkRNAseq-main-create-design-file` |

Everything else - how the counts are tested, what counts as significant, what the figures are labelled, which
genes the analyst wants to see - is a **setting**, and settings change during an analysis. Keeping them in their
own file means a rebuild of the design files never overwrites them.

## Trigger

Fire this skill when:
- the input data are located and the design file is built, and the analysis is about to start
- someone asks "what threshold are we using", "how many top genes", "which genes should be highlighted",
  "is the data stranded", "what is the viewer called"
- a setting changes mid-analysis and the record has to be corrected

Do NOT fire for the data locations (`bulkRNAseq-main-locate-input-data`), for the samples, groups or comparisons
(`bulkRNAseq-main-create-design-file`), or for figure colours (the project colour sheet).

## Why This Exists

Without it: each chapter invents its own padj cut-off, the number of top variable genes differs between the PCA
and the heatmap, the viewer headline is typed twice, and the methods section is written from memory at the end.

With it: one file, filled once, read by every chapter, with every value either read from the pipeline or
answered by the analyst - and anything still open visibly marked `ASK`.

## Core Capabilities

1. Read the settings that the pipeline already knows - strandedness, read length, paired-end, quantification
   level, species and annotation release - instead of asking for them.
2. Ask the analyst for the ones that are scientific choices, in one round.
3. Write `<project_id>.analysis.settings.json` with `ASK` wherever an answer is still missing.
4. Carry the house defaults for the bioLOGIC viewer so only the project-specific values have to be given.

## Scope

One task: record the settings. Running DESeq2, drawing a heatmap or uploading to the viewer are out of scope -
those chapters read this file. The skill never changes the design table, the model table or the provenance
record.

## Workflow

### 1. Read what can be read

Run the script with the records that already exist; it fills these without asking:

| setting | read from |
|---|---|
| `library.paired_end` | the project metadata JSON (or the samplesheet columns) |
| `library.strandedness` | the pipeline's strand check: `samplesheets/*samplesheet*.csv` or `multiqc_strand_check_summary_table.txt`; a single value only when every sample agrees |
| `library.read_length` | the median raw read length in `multiqc_general_stats.txt` |
| `data.quantification_level`, `data.counts_file`, `data.tpm_file` | the input-data record |
| `project.species`, `project.genome_build`, `project.annotation_release` | the project metadata JSON |
| `analysis_scope.comparisons`, `analysis_scope.lrt_models` | the model table |

An inferred strandedness that is **not** unanimous across samples is written `ASK` with the per-sample values
noted, because a mixed library is a question for the analyst, not an average.

### 2. Ask the analyst (one round, `ask_user`, never guessed)

1. **DE engine and model** - DESeq2 Wald per comparison plus an LRT per `LRT_` column is the usual route;
   confirm it, and ask for any covariate (batch, litter, collection day) that belongs in the model.
2. **Significance thresholds** - adjusted p-value cut-off for calling a gene; whether tables are filtered by
   fold change at all; the fold change used to highlight genes in figures.
3. **Top variable genes** - how many of the most variable genes feed the PCA and the sample heatmaps.
4. **Genes of interest** - the genes the analyst wants highlighted and correlated against (the perturbed gene
   usually belongs here).
5. **Timecourse** - whether one of the design columns is a time axis, and in which units; `none` for most
   projects.
6. **Display labels** - the short project name used in the viewer, the headline and side label of the count
   table, and the heatmap headline. Defaults exist; they only need confirming.
7. **bioLOGIC viewer** - whether a viewer is wanted, and if so the database and the lab categories table.
   The DB host, port, user and password file are **not** asked into the record: it stores `LOCAL_CONFIG` and
   `local_config` (`envs/local_connections/biologic_db.local.json`); if that local file is missing, ask the analyst
   for the values and write them there (mode 600), never into the record.
8. **Methods details** - the tissue and how it was collected, and the manuscript title and abstract for the
   report front page, if they exist yet.
9. **External results** - whether DE tables or a PCA computed elsewhere should be imported rather than
   recomputed; `none` for most projects.

Anything the analyst defers stays `ASK`; it is better to render a report with a visible `ASK` than with a
number nobody chose.

### 3. Write the record

```bash
python scripts/create_analysis_settings.py --project-id <ID> \
    --metadata <repo>/design/<ID>.metadata.json --model <repo>/design/model.table.txt \
    --input-data <repo>/design/<ID>.input_data.yaml --results-dir <nf-core results> \
    --answers <repo>/design/<ID>.settings.answers.json --outdir <repo>/design
```

The `reproducibility` block is filled from `--container` (default the Crick image
`/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif`), `--docker-repo` /
`--docker-tag` (default `boeings/r450.python310.ubuntu.22.04:2026.11`) and `git remote get-url origin` of the
repository above `--outdir` (`--git-repo-dir` to override). The script hashes the `.sif` (about 20 s;
`--no-hash` to skip) and reads the tag digest and its `uk.ac.crick.babs.sif.sha256` label from Docker Hub with
`curl` (python `urllib` fails certificate verification on some Crick hosts). `docker_matches_crick_image: true`
is the evidence that the Docker Hub tag cited in the methods is the image the analysis ran in; if it is `false`
or `ASK`, stop and ask the analyst which tag to cite. The Crick v3 image was confirmed equal to tag `2026.11`
on 2026-12-02 (sha256 `a1cf25cb...b9b0`).

The answers file is the analyst's own answers in the same shape as the record (template
`templates/settings.answers.json.template`); it is kept beside the record so the next run reproduces it.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Project metadata | `.json` | `project`, `samples`, `comparisons` | `<repo>/design/<ID>.metadata.json` |
| Model table | `.txt` (TSV) | `comparison`, `comparisonID`, `test`, `type` | `<repo>/design/model.table.txt` |
| Input-data record | `.yaml` | `quantification_level`, `nfcore_rnaseq.counts_used`, `tpm_used` | `<repo>/design/<ID>.input_data.yaml` |
| Analyst answers | `.json` | any subset of the record's sections | `<repo>/design/<ID>.settings.answers.json` |

## Output Structure

```text
<repo>/design/
  <project_id>.analysis.settings.json   # the record every analysis chapter reads
  <project_id>.settings.answers.json    # the analyst's answers, input of the build script
```

Sections of the record:

| section | holds |
|---|---|
| `project` | id, species, genome build, annotation release (copied, so the file stands alone) |
| `library` | paired end, strandedness, read length |
| `data` | quantification level, the counts and TPM files the analysis reads |
| `analysis_scope` | DGE / LRT switches, engine, model and covariates, the comparison and LRT names, external results |
| `thresholds` | adjusted p-value cut-off, fold-change rules for tables and for figure highlighting |
| `exploratory` | number of top variable genes, genes of interest |
| `timecourse` | design column and units, or `none` |
| `display` | short project name, count-table headline and side label, heatmap headline |
| `biologic` | whether a viewer is wanted, database, lab categories table, db user and host |
| `reporting` | tissue, collection details, manuscript title and abstract |
| `reproducibility` | container image (Crick `.sif` path + sha256), Docker Hub URI / tag / digest, whether the Docker tag was built from that exact `.sif` (label `uk.ac.crick.babs.sif.sha256`), definition-file URL, project GitHub URL; all read, never asked. The methods chapter (module *Software and reproducibility* and its container box) reads this block |

## Gotchas

Strandedness is a property of the library, not a preference. Read it from the pipeline's own strand check; a
samplesheet that says `auto` records what was asked for, not what the data are.

Read length as reported by FastQC is the raw length; after trimming it is shorter and varies per read. Record
the raw median and say so - a report that quotes the trimmed mean as "the read length" is wrong.

Thresholds are a reporting decision and belong here, not in the code of a chapter. A chapter that hard-codes
`padj < 0.05` will disagree with this file the first time the analyst changes their mind.

Genes of interest are gene **symbols** in the annotation release the counts belong to. A symbol that has been
renamed between releases silently matches nothing; check it against the gene names of the counts matrix.

The record is settings, not results: nothing computed from the data (gene counts passing a filter, numbers of
significant genes) belongs in it.

## Safety

- Read-only on the pipeline results and on the other design records; the only files written are the record and
  the answers file in `<repo>/design/`.
- Nothing is inferred from a sample name or a folder name; unresolved values are written `ASK` and raised.
- No heavy compute: the script reads small text files only.
- Internal connection details never go into the repository; they live in the untracked local config. When they are missing, ASK THE USER (internal BABS analyst) for them - never guess, search other projects or hard-code. The record (tracked in git) holds `"LOCAL_CONFIG"` for `db_host`, `db_port`, `db_user` and the
  project-relative `local_config` path; scripts resolve them with `bl_connection()` (website module).

### Checklist

- [ ] No internal connection details (DB host, port, DB user, password-file path) in any tracked file: settings carry `LOCAL_CONFIG` + `local_config`; every connecting script resolves them with `bl_connection()`; `git grep` for the host / port / password folder returns nothing.
- [ ] Every value either read from the pipeline, answered by the analyst or left `ASK`.

## Integration with Bio Orchestrator

Runs after `bulkRNAseq-main-locate-input-data` and `bulkRNAseq-main-create-design-file`, and before the first analysis
chapter. The DE chapter reads `analysis_scope` and `thresholds`; the PCA and heatmap chapters read
`exploratory`; the report front matter and methods read `reporting` and `display`; a viewer upload reads
`biologic`. Figure colours come from the project colour sheet, not from this file.

## Maintenance

Review whenever a threshold, a covariate or a gene of interest changes, when a timecourse is added, or when the
viewer destination changes. Re-run the build script with the updated answers file rather than hand-editing the
record. Staleness signals: a chapter that carries its own threshold; a `ASK` that has been in the record since
the analysis started.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

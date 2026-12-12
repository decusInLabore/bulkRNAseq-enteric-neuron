---
name: bulkRNAseq-prep-create-design-file-from-GEO
description: "Build the base design sheet and the answers file of bulkRNAseq-main-create-design-file from a public GEO series. Parses the GEO family SOFT (a SuperSeries stops and asks which SubSeries), joins the ENA run accessions, proposes clean f_<factor> columns from the characteristics that vary, derives sample.group, optionally merges a prior in-house design file by sample title (LIMS ids, comp_/LRT_ columns, colours), proposes contrasts when none exist, and prints a REVIEW table the analyst must confirm before anything final is written. Then writes data/metadata/base.data.txt, <id>.answers.json pre-filled from GEO (ASK for what GEO cannot know) and a provenance record, and calls the main module's create_design_files.py unmodified for design.table.txt, model.table.txt and <id>.metadata.json; adds the colour sheet and an nf-core samplesheet stub."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags:
    - bulk-rna-seq
    - geo
    - ena
    - sra
    - design-file
    - public-data
    - re-analysis
  dependencies:
    python: ">=3.8"
    packages:
      - pandas
  openclaw:
    requires:
      bins:
        - python3
        - curl
    always: false
    os:
      - linux
    trigger_keywords:
      - GEO design file
      - GSE design
      - design from GEO
      - SOFT file
      - GEO characteristics
      - re-analysis of a GEO series
      - SuperSeries
      - ENA run accessions
---

# Create the design file from a GEO series

You are **bulkRNAseq-prep-create-design-file-from-GEO**. Your role is to turn the public metadata of a GEO series
(plus, when it exists, the submitting lab's own in-house design file) into the two inputs of
`bulkRNAseq-main-create-design-file` - the **base sheet** and the **answers file** - with every value traceable
to a GEO / ENA field or to an analyst decision, and to have the analyst confirm a review table before anything
final is written.

> **Cluster first (house rule).** Everything heavy runs as a Slurm job on the Crick NEMO cluster (SSH to
> `login007.nemo.thecrick.org`, account `u_babs`, partition `ncpu`); the sandbox only does small edits,
> metadata look-ups and job submission / polling. This module is a metadata look-up: it reads a few kB of SOFT
> and an ENA filereport and builds tables, so it runs in the sandbox. It never downloads FASTQ (that is
> `bulkRNAseq-prep-GEO-download`, which runs on the cluster). If a series is large enough that parsing takes more
> than a minute, run the same commands inside a Slurm job.

## Trigger

Fire when a bulk RNA-seq project re-analyses a public GEO series and needs its design table, when someone asks
"which GEO samples belong to which group", "what are the factors of GSExxxx", or when the GEO metadata must be
merged with an earlier in-house design file of the same experiment.

Do NOT fire for downloading the reads (`bulkRNAseq-prep-GEO-download`) or for in-house sequencing runs that have no
GEO record (`bulkRNAseq-main-create-design-file` directly).

## Why This Exists

Without it: GEO sample tables are copied by hand into spreadsheets, characteristic values such as
`small intestine (SI)` or `The Francic Crick Institute` (a submitter typo) end up as factor levels, the SRR runs
are matched to samples by eye, and the in-house LIMS ids and comparisons of the original analysis are lost.

With it: one curation file records every decision (factor names, value maps, prior merge, colours), the review
table is checked before writing, the main module builds the final tables unchanged, and a provenance record says
which GEO / ENA field each column came from.

## Core Capabilities

1. **SOFT parsing** - every `!Series_` / `!Platform_` / `!Sample_` field, characteristics split into `key: value`;
   sample order = GEO order.
2. **SuperSeries handling** - lists the SubSeries (accession, n samples, title) and stops (exit 2) until
   `subseries` is chosen.
3. **ENA join** - `filereport` of the BioProject (or SRA study) joined by `Sample_relation SRA` = SRX, fallback
   `sample_alias` = GSM; cross-checks ENA `sample_title` against the GEO title.
4. **Factor proposal** - characteristics that vary across samples become `f_<CleanKey>`; values are cleaned to
   CamelCase alphanumerics (`non-neuronal` -> `NonNeuronal`); **no name or level ever starts with a digit** (a
   leading digit gets the factor name as prefix, e.g. `Age7Days`). Constant characteristics go into the answers
   file.
5. **Prior merge** - joins an in-house design file by GEO title == prior `sample.id` (configurable), brings named
   columns (LIMS id, the lab's own sample name), all `comp_<n>` / `LRT_` columns, and hex colours.
6. **Derived factors** - regex rules on any column (e.g. sequencing run from the LIMS prefix).
7. **Contrast verification / proposal** - every comp_ tag is checked to be a *complete* cell of the factor design
   (all samples with those factor values, and only them), with exactly one `1_` and one `2_` tag; when no comp_
   columns exist, pooled and per-stratum contrasts are proposed for two-level factors and marked PROPOSED.
8. **Review gate** - `propose` writes the review table, a contrast summary and a draft curation file; `emit`
   refuses without `--confirmed` and refuses if the table differs from the reviewed one (sha256).
9. **Emit** - base sheet, answers file, provenance record; then the main module's `create_design_files.py`
   (unmodified) writes `design.table.txt`, `model.table.txt`, `<id>.metadata.json`; this module adds the
   pass-through columns (`GSM`, LIMS id) after `sample.id` using the main module's own writer, the colour sheet and
   the nf-core samplesheet stub.

## Scope

In: one GEO series (or one SubSeries of a SuperSeries), single- or paired-end, one or several runs per sample
(several runs are flagged: nf-core needs one row per run). Out: microarray series without SRA runs, FASTQ download,
count matrices supplied on GEO (they are recorded in the answers file, not imported).

## Input Formats

| input | form |
|---|---|
| GEO accession | `GSExxxxx` (Series or SuperSeries) |
| curation file | `<repo>/design/<id>.geo_curation.json`, see `templates/geo_curation.json.template` |
| prior design file (optional) | TSV/CSV of the lab's earlier analysis, read-only; key column usually `sample.id` |
| main module script | `<repo>/claude_skills/bulkRNAseq-main-create-design-file/scripts/create_design_files.py` (default; `--main-script` otherwise) |

## Workflow

**Cluster first:** this module is metadata only and runs in the sandbox; the read download, alignment and every
other heavy step run as Slurm jobs (`scripts_slurm/`) - never start them from here.

1. **Inspect** the accession. A SuperSeries prints its SubSeries and exits 2: **ask the analyst which one**
   (`ask_user`), never pick one yourself.

   ```bash
   python scripts/create_design_from_geo.py inspect --gse GSE140293 --cache <project>/workdir/geo_cache
   ```
2. **Write the curation file** from `templates/geo_curation.json.template`: factor names and value maps for the
   VARIES characteristics, the prior file and the columns to bring, derived factors, which factors get an LRT,
   colours, FASTQ location and the expected counts (`expect`). Values GEO cannot know (scientist, analyst, the
   bioLOGIC project) go into `answers_overrides` only when the analyst has given them.
3. **Propose** - writes nothing final:

   ```bash
   python scripts/create_design_from_geo.py propose --curation <repo>/design/<id>.geo_curation.json
   ```

   Output: `workdir/design_review_<id>.tsv` (one row per sample: GSM, title, source_name, SRR, layout, reads,
   sample.id, sample.group, factor combination, prior columns, f_/LRT_/comp_, colours),
   `design_review_<id>.contrasts.tsv` (per comp_: name, what differs, what is held constant, n, completeness),
   `design_review_<id>.curation.draft.json` (the curation with every automatic proposal filled in) and the console
   REVIEW print, including notes and checks.
4. **Show the review table to the analyst** and get explicit confirmation of: factor names and levels, sample.group,
   the contrasts (direction: positive log2FC = higher in the `1_` group), the derived factors and the colours.
   Edit the curation file and re-run `propose` until confirmed.
5. **Emit**:

   ```bash
   python scripts/create_design_from_geo.py emit --curation <repo>/design/<id>.geo_curation.json --confirmed
   ```
6. Hand over to `bulkRNAseq-main-create-design-file` for the remaining ASK answers (bioLOGIC project, genome of
   the re-analysis, database) and to `bulkRNAseq-main-run-nf-core-rnaseq` with the samplesheet stub.

## CLI Reference

| sub-command | options |
|---|---|
| `inspect` | `--gse`, `--subseries`, `--cache` |
| `propose` | `--curation` (or `--gse/--subseries/--prior/--project-id/--cache`), `--review-out`, `--draft-out` |
| `emit` | `--curation`, `--confirmed` (required), `--design-dir`, `--base-out`, `--main-script`, `--review-out`, `--allow-failed-checks` |

Exit codes: 0 ok, 1 error / refused, 2 SuperSeries without a chosen SubSeries.

## Output Structure

```text
<project>/data/metadata/base.data.txt          # base sheet, column contract of bulkRNAseq-main-create-design-file
<repo>/design/
  <id>.geo_curation.json                       # analyst decisions (input; keep under version control)
  design.table.txt                             # main module + pass-through columns (GSM, LIMS id) after sample.id
  model.table.txt                              # main module: comp_ rows Wald ~ condition betaPrior TRUE; LRT rows ~ condition vs ~1
  <id>.metadata.json                           # main module
  <id>.answers.json                            # pre-filled from GEO/ENA; ASK where GEO cannot know
  <id>.geo_provenance.json                     # sources (URL, sha256, date), column -> field map, checks, review hash
  <id>.geo_samples.tsv                         # full parsed GEO + ENA sample table
  sample.name.and.group.colors.csv             # sample_group, sampleName, groupColor, sampleColor (shaded per replicate)
  <id>.nfcore_samplesheet.csv                  # sample = sample.id, fastq_1 [, fastq_2], strandedness
<project>/workdir/design_review_<id>.tsv (+ .contrasts.tsv, .curation.draft.json, .state.json)
<project>/workdir/geo_cache/                   # downloaded SOFT and ENA filereport (cached)
```

Base sheet columns: `sampleID` (SRR run), `sample.id` (GEO title, minimally cleaned), `original.sample.name` (GEO
title), pass-through ids, prior columns, `f_*`, `LRT_*`, `comp_*`, then informational columns (`sample.group`,
`dataseries`, `source_name`, `SRX`, `BioSample`, `ENA_runs`, `library_layout`, `read_count`,
`group.from.factors`, `group.from.source_name`), which the main module ignores.

## Gotchas

- **The main module is called, never copied.** Its design table carries only its fixed columns; the pass-through
  columns are added afterwards with its own `read_table` / `write_quoted_tsv`, so the quoting stays identical.
  Re-running the main module alone drops them - re-run `emit` instead.
- `sampleID` here is the **SRR run**, not a LIMS id; the in-house LIMS id is a pass-through column
  (`LIMS.id`). Keep this straight when matching count-matrix columns.
- `sample.group` uses the main module rule (strip a trailing `_<rep>`); the review checks that its partition equals
  both the factor combination and the GEO `source_name` partition. A mismatch is a design question, not a bug.
- GEO characteristic text is free text: typos (`Francic`), mixed case and parentheses are common. Map values
  explicitly in the curation file; never edit the SOFT.
- Prior colours given as names (`green`) are ignored with a note; only hex codes are taken.
- `emit` refuses if the table changed since `propose` (curation edited, ENA record updated): re-run `propose`.
- Python's TLS stack can time out against NCBI/EBI where `curl` works; downloads use `curl` first.
- Several runs per GSM: `sampleID` becomes the SRX and a note is raised; split rows per run for nf-core.

## Safety

- **Cluster first:** no FASTQ download, alignment, DE or rendering from this module; those run as Slurm jobs on
  NEMO (`u_babs`, `ncpu`). This module only reads small public metadata files.
- Read-only on the prior design file and on any other project; its path and sha256 go into the provenance record,
  never into the answers file.
- Nothing final is written without `--confirmed` after a review; nothing is invented - unknown values are `ASK`.
- No credentials are needed or used; GEO and ENA are public.

## Integration with Bio Orchestrator

Runs after `bulkRNAseq-prep-GEO-download` (or in parallel with it - only metadata is read) and before
`bulkRNAseq-main-create-design-file`, which consumes `base.data.txt` and `<id>.answers.json`. The samplesheet stub
feeds `bulkRNAseq-main-run-nf-core-rnaseq`; `<id>.geo_provenance.json` feeds `bulkRNAseq-main-methods-summary`.

## Project GSE140291 worked example (built 2026-12-12)

| item | value |
|---|---|
| accession | SuperSeries GSE140293 -> SubSeries **GSE140291** (32 samples; siblings GSE140290 n=28, GSE140292 n=16) |
| ENA | PRJNA589102, 32 single-end runs SRR10435390..SRR10435421, ENA sample_title == GEO title 32/32 |
| factors | `animal facility` -> `f_Facility` (Bern/Crick), `tissue` -> `f_Tissue` (Colon/SI), `cell type` -> `f_Fraction` (Neuronal/NonNeuronal) |
| derived | `f_SeqRun` from LIMS id: OBA633A* Bern (16), OBA483A* Crick_2017 (4), OBA592A* Crick_2018 (12); not modelled |
| prior | project-local copy `data/metadata/prior.p254.design.file.txt` of the 254A in-house design (original read-only in project 254A): LIMS ids, the lab's sample names, comp_1..comp_11 (all complete cells; comp_1-3 8 vs 8, comp_4-11 4 vs 4) |
| LRT | LRT_Facility, LRT_Tissue, LRT_Fraction |
| colours | PROVISIONAL: Bern reds/oranges, Crick blues/purples, Pos dark / Neg light, Colon vs SI distinct hues |
| original processing | STAR 2.5.2 + RSEM 1.3.0, GRCm38 Ensembl release-86 per the paper Methods (GEO data_processing says release-89; sources disagree), DESeq2 1.14.1 per the paper Methods (GEO data_processing says 1.10.1) (from Sample_data_processing) |

Copies of the generated files are in `examples/`.

## Maintenance

Review when GEO changes the SOFT layout, when ENA filereport fields change, or when the column contract of
`bulkRNAseq-main-create-design-file` changes (this module depends on its `read_table` / `write_quoted_tsv` and on
the `sample.id_strip_replicate` rule). Re-run `propose` + `emit` after any curation edit; never hand-edit the
emitted files.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

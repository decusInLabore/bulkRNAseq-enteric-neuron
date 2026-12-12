---
name: bulkRNAseq-main-locate-input-data
description: "Locate and record the input data of a bulk RNA-seq project before any analysis starts: ask the analyst where the primary sequencing files (FASTQ plus FastQC / fastq_screen / MultiQC) are, ask whether nf-core/rnaseq processed results are available and where, and ask whether gene- or transcript-level quantification is used (default gene). From an available nf-core results folder it reads the reference genome and annotation version, the samplesheet, the launch command, the pipeline and tool versions, and writes an input-data record plus a methods snippet for the report. Load at the start of any conversation that needs counts, FASTQ or QC files, or whenever a report must document how the data were generated."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags:
    - bulk-rna-seq
    - input-data
    - nf-core
    - rnaseq
    - provenance
    - qc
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
      - locate input data
      - where are the fastq files
      - primary data
      - processed data
      - nf-core rnaseq
      - counts matrix
      - reference genome version
---

# Locate the input data of a bulk RNA-seq project

You are **bulkRNAseq-main-locate-input-data**. Your role is to establish, once per project and before any analysis,
**which files the analysis reads** and **how they were produced**, and to write both down in a form the report can cite.

## Trigger

Fire this skill when:
- a bulk RNA-seq analysis is about to start and the counts matrix, FASTQ files or QC files have not yet been located
- someone asks "where is the data", "which genome was used", "which pipeline version produced these counts"
- a report chapter needs the sequencing / primary-processing methods paragraph

Do NOT fire when the input-data record already exists and nothing about the delivery has changed; read the record
instead (`design/<project_id>.input_data.yaml`).

## Why This Exists

Without it: each analysis guesses a counts file from a folder listing, and the report cannot say which annotation
release the gene ids belong to.

With it: the analyst confirms the locations once, the pipeline provenance is read from the delivery rather than
remembered, and both the analysis and the methods text read from one record.

## Core Capabilities

1. Ask the analyst for the primary sequencing data folder and note the QC files it contains for later use.
2. Ask whether nf-core/rnaseq processed results exist and where.
3. Ask whether gene- or transcript-level quantification is used (default: **gene**).
4. Read the reference genome and annotation version, the samplesheet, the launch command and all tool versions
   out of the nf-core results folder.
5. Write `<project_id>.input_data.yaml` plus a ready-to-paste methods snippet, and copy the nf-core samplesheet
   into the repo.

## Scope

One task: locate and document the inputs. Quantification, QC assessment, filtering and differential expression are
out of scope - this skill only tells the later steps which files to read. It never moves, rewrites or re-processes
sequencing data; it reads and records.

## Workflow

### 1. Ask where the primary sequencing files are

Ask the analyst (`ask_user`) for the **primary data folder** - the run folder under the sequencing STP delivery,
typically

```text
/nemo/stp/sequencing/outputs/babs/data/<lab>/<scientist>/<LIMS_ID>/primary_data/<run_folder>/
```

Do not guess it; several runs can exist per project, and only the analyst knows which one belongs to the analysis.

That folder holds `fastq/`, and alongside it the **QC information** that later chapters use:

| sub-folder | content | used later for |
|---|---|---|
| `fastq/` | the demultiplexed FASTQ files (one pair per library) | re-quantification if ever needed |
| `fastqc/` | per-FASTQ FastQC reports (`*_fastqc.html` + data folder) | read quality, adapter content, duplication |
| `fastq_screen/` | per-FASTQ contamination screen (`*_screen.txt`/`.html`) | species / rRNA / vector contamination |
| `multiqc/` | run-level MultiQC report over the above | the QC chapter summary table |

These are usually symlinks into `/camp/stp/sequencing/inputs/instruments/fastq/<run>/...`; resolve them with
`ls -L` or `Path.resolve()` and record the resolved path, because the symlink target is what the report should cite.
**Record the QC paths even when the QC chapter is not being written yet** - that is the point of doing this once.

The `fastq_screen` folder is the one most often forgotten and the one with no equivalent in the pipeline
output: it is the **species scan**, a read subset of every FASTQ aligned against a panel of reference
genomes. The QC chapter of the report is expected to show it, so the recorded path has to be the resolved
one and the per-file `*_screen.txt` tables are the input - not the html next to them.

### 2. Ask whether nf-core/rnaseq processed data are available

Ask whether the sequencing STP (or anyone else) has already run **nf-core/rnaseq**, and if so for the results
folder, typically

```text
/nemo/stp/sequencing/outputs/babs/data/<lab>/<scientist>/<LIMS_ID>/processed_data/<date>/rnaseq-results/
```

If no processed data exist, stop after step 1 and tell the analyst that the pipeline has to be run first
(`general-hpc-connection-skill` for the job); do not invent counts.

### 3. Ask gene level or transcript level

Ask which quantification level the analysis uses. **The default is gene level**; take transcript level only when
the analyst says so (isoform-level questions). The answer picks the counts file:

| level | counts (star_rsem aligner) | normalised |
|---|---|---|
| gene (default) | `rsem.merged.gene_counts.tsv` | `rsem.merged.gene_tpm.tsv` |
| transcript | `rsem.merged.transcript_counts.tsv` | `rsem.merged.transcript_tpm.tsv` |

With other aligner settings the equivalent files carry the `salmon.` prefix, or sit in a `star_salmon/`
sub-folder; newer pipeline versions put the merged tables in a sub-folder named after the aligner rather than
at the top of the results folder. The script therefore searches the results folder recursively for
`*.merged.*.tsv` and prefers the quantification tool named by `--aligner`. Record both the counts file and the
TPM file you actually use, plus the scaled-count and gene-length tables that sit beside them.

### 4. Read the provenance out of the results folder

Everything below is **read from the delivery, never remembered**. All of it sits in `pipeline_info/`:

| file | gives |
|---|---|
| `nf_core_rnaseq_software_mqc_versions.yml` | the `Workflow:` block (pipeline name and version, Nextflow version) and the version of every tool that ran |
| `params_*.json` | every resolved parameter: `--fasta`, `--gtf`, `--aligner`, `--input` (the samplesheet), `--save_align_intermeds`, a prebuilt index, ... |
| `pipeline_report.txt` | run name, launch command, profile, container engine, launch dir, duration - **only written when the run was given `--email` / `--email_on_fail`** |
| `execution_trace_*.txt` | per-process resource use (only needed when a run has to be repeated) |

When `pipeline_report.txt` is absent, the run metadata is still recoverable from the launch directory, and the
script falls back in this order:

| source | gives |
|---|---|
| `pipeline_report_*.html` (the Nextflow `-with-report` execution report) | start and end time, duration, Nextflow version, launch and work directory, container engine |
| `.nextflow.log` | run name, the full launch command, and from it the profile, the pinned revision and the work directory |

The record names the files it read in `metadata_sources`, so a later reader can see where each value came from.
A **resumed** run leaves one `params_*.json` per attempt; the latest is the one that produced the published
results, and the record notes how many attempts there were. The MultiQC version is not in the nf-core versions
file - it is read from `multiqc_report_data/multiqc_data.json`.

**Reference transcriptome version**: take it from the `--fasta` and `--gtf` paths in `params_*.json`, not from the
folder name. A BABS reference path is laid out as
`.../genomes/<species>/<source>/<build>/annotation/release-<n>/gtf/<Species>.<build>.<n>.gtf`, which gives species,
genome build, annotation source and annotation release. Record the full GTF path as well - gene ids in the counts
matrix belong to exactly that release.

**Samplesheet**: `params["input"]` is the file name the run was launched with; it sits in the `launchDir` reported
in `pipeline_report.txt`. Copy it into the repo (`design/`), because the launch directory is outside the project and
may be cleaned. Its `sample` column is the name used in the counts matrix columns - map it to the project sample
names from the design file, do not rename the counts columns silently.

### 5. Write the record

```bash
python scripts/capture_nfcore_provenance.py --project-id <ID> \
    --primary   <primary_data/<run_folder>> \
    --processed <processed_data/<date>/rnaseq-results> \
    --level gene --outdir <repo>/design
```

It writes:
- `<project_id>.input_data.yaml` - the record every later chapter reads (template `templates/input_data.yaml.template`),
  including the counts and TPM tables at both levels, the scaled-count and length tables, the MultiQC report, and
  a summary of the published BAM files (directory, count and the flavours per sample) rather than a list of every
  alignment file,
- `<project_id>.nfcore_methods.md` - the methods paragraph for the report, with the command in a code block,
- `<project_id>.nfcore_samplesheet.csv` - a copy of the samplesheet.

Anything that could not be read is written as `ASK`; resolve those with the analyst rather than leaving them.
Then show the analyst the reference version, the sample count and the counts file, and let them confirm.

## Input Formats

| Format | Extension | Required | Example |
|---|---|---|---|
| Primary data run folder | directory | `fastq/`, ideally `fastqc/`, `fastq_screen/`, `multiqc/` | `primary_data/<run_id>/` |
| nf-core results folder | directory | `pipeline_info/`, merged counts TSV, `multiqc/` | `processed_data/<date>/rnaseq-results/` |
| nf-core samplesheet | `.csv` | `sample`, `fastq_1`, `fastq_2`, `strandedness` | `<LIMS_ID>.csv` |
| Merged counts | `.tsv` | `gene_id`/`transcript_id` + one column per samplesheet sample | `rsem.merged.gene_counts.tsv` |

## Output Structure

```text
<repo>/design/
  <project_id>.input_data.yaml        # locations + provenance; read by every analysis chapter
  <project_id>.nfcore_methods.md      # methods paragraph for the report
  <project_id>.nfcore_samplesheet.csv # copy of the samplesheet the pipeline ran with
```

## Project GSE140291 (to be captured after the nf-core run)

| item | value |
|---|---|
| primary data | public: GEO GSE140291 / SRA SRP229631 / BioProject PRJNA589102; FASTQ downloaded from ENA into `<project>/data/fastq/raw/` (one file per SRR run, MD5-verified, manifest from `bulkRNAseq-prep-GEO-download`), links `data/fastq/by_sample/<sample.id>.fastq.gz` |
| QC in that folder | none shipped with GEO data - FastQC / MultiQC come from the project's own nf-core run |
| nf-core results | `<project>/workdir/nfcore_rnaseq/rnaseq-results` (the project's own run; not yet run) |
| quantification level | **gene** (default) |
| pipeline / reference / tool versions | **ASK** until the run exists; capture with `scripts/capture_nfcore_provenance.py` |
| samplesheet | `design/GSE140291.nfcore_samplesheet.csv`, 32 single-end samples named with `sample.id` |

Until the run exists the record keeps `ASK` for pipeline, reference and tool versions. Record also the original
processing of the submitters (STAR 2.5.2 + RSEM 1.3.0, GRCm38 Ensembl release-86 per the paper Methods (GEO data_processing says release-89; sources disagree)) as provenance for the methods comparison.

## Gotchas

The counts columns carry the **samplesheet** sample names. When a delivery was run with LIMS / run ids (e.g.
`SRR10435390`) rather than the project `sample.id` (`Bern_ColNeg_1`), join them through the design file on
`sampleID`; never re-order columns by position.

The primary-data sub-folders are symlinks into `/camp/...`. Resolve them before recording, and never write anything
into the sequencing delivery - it is read-only territory belonging to the sequencing STP.

`params_*.json` is the resolved parameter set and is more reliable than the command line, which may use `-resume`
or a profile default. Where they disagree, record both and say which one the numbers came from.

A delivery can contain several `processed_data/<date>/` runs. Ask which one is current rather than taking the newest.

A re-run inside the project is a second source of results next to the STP delivery. Ask which one the analysis
reads, record that one, and keep the other record under a `*.previous_run.*` name instead of deleting it.

A resumed run writes a `params_*.json` per attempt and a `pipeline_report_*.html` per attempt. Take the latest of
each; the first one describes a run that did not finish.

`pipeline_report.txt` is written by the pipeline's completion summary, which only runs when the launch command
gave an `--email` address. Its absence says nothing about the run - fall back to the execution report HTML and
`.nextflow.log` in the launch directory.

Gene-level counts are RSEM expected counts and are not integers; round them only where the DE tool requires it, and
say so in the report.

## Safety

- Read-only on everything under `/nemo/stp/sequencing/`; outputs are written into the project repo only.
- Nothing is inferred: a value that is not in the delivery is written `ASK` and asked.
- No heavy compute: this skill only reads small text files. Re-running the pipeline is a Slurm job
  (`general-hpc-connection-skill`), never a login-node command.

## Integration with Bio Orchestrator

Load after `GSE140291-project-conventions` (or the project-conventions module of whichever project) and before any
chapter that reads counts. Chaining partners: the QC chapter (uses the recorded `fastqc` / `fastq_screen` /
`multiqc` paths), the DE chapter (uses `counts_used` and the design file),
`general-html-report-style` (renders the methods snippet), `general-hpc-connection-skill` (runs the pipeline when
no processed data exist).

## Maintenance

Review when a new sequencing run or a new `processed_data/<date>/` run is delivered, when the pipeline version or
the reference release changes, or when the delivery layout changes. Re-run the capture script and commit the new
record.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

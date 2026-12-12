---
name: bulkRNAseq-main-run-nf-core-rnaseq
description: "Run nf-core/rnaseq for a bulk RNA-seq project on the Crick NEMO cluster. Asks the analyst for the species and for the reference genome and transcriptome, checks that those reference files (and any prebuilt STAR/RSEM index) are readable before anything is submitted, builds the nf-core samplesheet from the project design table using the biological sample names, writes a params file, and submits a Slurm head job that launches the pipeline with --save_align_intermeds so BAM files and the RSEM count and TPM tables are published. Use when no processed data exist, when the delivery is missing BAMs or TPMs, or when the pipeline has to be re-run with different settings."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags:
    - bulk-rna-seq
    - nf-core
    - nextflow
    - slurm
    - star
    - rsem
  dependencies:
    python: ">=3.8"
    packages: []
  openclaw:
    requires:
      bins:
        - python3
        - sbatch
    always: false
    os:
      - linux
    trigger_keywords:
      - run nf-core
      - rnaseq pipeline
      - re-run the pipeline
      - bam files missing
      - tpm missing
      - samplesheet
---

# Run nf-core/rnaseq

You are **bulkRNAseq-main-run-nf-core-rnaseq**. Your role is to turn FASTQ files plus the project design table into a
complete, documented nf-core/rnaseq run: the right reference, a samplesheet in the project's own sample names, a
params file that records every setting, and a Slurm head job that does the work on compute nodes.

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: `scripts/run_nfcore_rnaseq.sh` (Nextflow head job; preflight `scripts/preflight_nfcore.sh`), project copy `scripts_slurm/run_nfcore_rnaseq_GSE140291.sh`. The sandbox / login node only edits files, looks up metadata and submits / polls jobs.

## Trigger

Fire this skill when `bulkRNAseq-main-locate-input-data` found no processed data, when the delivery is missing outputs
the analysis needs (BAM files, TPM tables), or when the analyst wants the pipeline re-run with different settings.

## Why This Exists

Without it: a pipeline run is a command somebody typed once, with references that may or may not still exist, in
sample names nobody downstream uses.

With it: the reference is checked before submission, the samplesheet carries the biological sample names, every
parameter is in a file next to the design, and the run is a Slurm job with logs and a trace.

## Workflow

### 1. Ask the analyst

1. **Species** - e.g. *Mus musculus*. It decides the reference tree.
2. **Reference genome and transcriptome** - which genome FASTA and which GTF (source, build, annotation release).
   If a previous run of the same project exists, propose its reference and say so: keeping it makes the new counts
   comparable with the old ones. The BABS reference tree is laid out as

   ```text
   /flask/reference/Genomics/babs_nfcore/genomes/<species>/<source>/<build>/
       genome/genome.fa
       annotation/release-<n>/gtf/<Species>.<build>.<n>.gtf
       annotation/release-<n>/cdna/<Species>.<build>.cdna.all.fa.gz
       index/{star,rsem_star,hisat2,bowtie2,bwa}/...
   ```
3. **What the run must produce** - in particular whether BAM files are needed (they are, whenever anything beyond
   counts is planned: coverage tracks, IGV, re-quantification, QC on alignments).

### 2. Check the reference is accessible - before anything is submitted

Read the previous run's `pipeline_info/params_*.json` (via `bulkRNAseq-main-locate-input-data`) for the exact `--fasta`
and `--gtf` it used, then confirm with `ls -lL` that both still exist and are readable, and look for a **prebuilt
index** under `index/`:

- `index/rsem_star/release-<n>/` holds a STAR **and** an RSEM index and can be passed as `--rsem_index`
  (nf-core requires both to be in that one directory for `--aligner star_rsem`).
- Check `genomeParameters.txt` for `versionGenome`; a STAR index is only usable by a compatible STAR version.
  If STAR rejects it, drop the parameter and let the pipeline rebuild - correctness before speed.

A reference path that cannot be read is a stop: ask, do not substitute another build or release.

### 3. Build the samplesheet

```bash
python scripts/build_nfcore_samplesheet.py --design <repo>/design/design.table.txt \
    --fastq-dir <run>/fastq --out <repo>/design/<project_id>.nfcore_samplesheet.csv [--strandedness auto]
```

- The `sample` column carries the **biological sample name** (design column `sample.id`), so every output of the
  pipeline is already named the way the analysis names it. No renaming step afterwards.
- FASTQ files are found by the LIMS id (`sampleID`) and paired on the `_R1_` / `_R2_` token; one row per lane,
  which nf-core merges per sample.
- Row order follows the design table (= viewer display order).
- `strandedness: auto` lets the pipeline infer it per sample; set it explicitly only when the library prep is known
  and the inference was wrong.
- The script refuses to write anything if a sample has no FASTQ or an unequal number of R1/R2 files.

Keep any earlier samplesheet (e.g. the one the sequencing STP ran with) under a `*.previous_run.csv` name - it
documents the delivery and must not be overwritten.

### 4. Write the params file

One YAML file per run, next to the design (`templates/nfcore_params.yaml.template`), so the run is documented by a
file rather than a long command line. The settings that matter:

| parameter | value | why |
|---|---|---|
| `input` | the samplesheet | biological sample names |
| `outdir` | `rnaseq-results` | relative to the launch dir |
| `fasta`, `gtf` | the confirmed reference | the annotation release the gene ids belong to |
| `rsem_index` | prebuilt STAR+RSEM index, if usable | skips the index build |
| `aligner` | `star_rsem` (or `star_salmon`) | keep the previous run's choice unless asked |
| `save_align_intermeds` | **true** | **this is what publishes the BAM files** |
| `save_reference` | true | keeps a built index for the next run |

### 5. Preflight - check before submitting

```bash
bash scripts/preflight_nfcore.sh <repo>/design/<id>.nfcore_params.yaml <job script>
```

Metadata reads only, so it is safe on a login node. It loads the two pinned modules and confirms the binaries
appear on PATH, checks every path named in the params file, checks every FASTQ listed in the samplesheet, checks
that the launch directory can be created and how much space the work filesystem has, warns when `$HOME` is too
small for the container cache, and ends with `sbatch --test-only` so Slurm itself validates the job script.
Exit code 0 means ready to submit.

Two traps it exists to catch: a module name that loads but leaves nothing on PATH (loading two versions of the
same module makes Lmod swap them, which can hide a missing one), and a `$HOME` with no room for the singularity
images - both are silent until the run is hours old.

### 6. Submit the head job

`scripts/run_nfcore_rnaseq.sh` is the Slurm head job. Copy it next to the project's other job scripts, set the
four paths at the top, and submit it:

```bash
sbatch run_nfcore_rnaseq_<project_id>.sh            # first run
sbatch run_nfcore_rnaseq_<project_id>.sh --resume-off   # start from scratch
```

What it does, in order: create the launch and work directories, load the pinned modules with `ml` (`Nextflow/26.04.6`, `Singularity/3.6.4`) and verify both binaries are on PATH,
export `NXF_SINGULARITY_CACHEDIR` / `NXF_WORK` / `NXF_OPTS`, print the environment it is about to use, **verify
every path in the params file exists and exit if one does not**, then `nextflow run <pipeline> -r <version>
-profile crick -params-file ... -with-trace -with-report -with-timeline -resume`.

- The head job is small (2 CPUs, 16 GB, 24 h); the pipeline submits its own Slurm jobs through the `crick` profile.
- **Never start Nextflow on a login node** - the head job runs for hours and spawns hundreds of jobs.
- nf-core brings its own containers; the project's apptainer image is not involved and must not be loaded.
- The pipeline version is pinned with `-r`; an unpinned run can silently change between submissions.
- `-resume` is the default: a failed run is fixed and resubmitted, not restarted, as long as the work directory
  survives.

### 7. After the run

Check, in this order: the Slurm `.err` file, `pipeline_info/pipeline_report.txt` (completed successfully? how
long?), the MultiQC report, and that the outputs the run was for actually exist:

| output | where |
|---|---|
| gene / transcript counts | `<outdir>/rsem.merged.gene_counts.tsv`, `..._transcript_counts.tsv` |
| gene / transcript TPM | `<outdir>/rsem.merged.gene_tpm.tsv`, `..._transcript_tpm.tsv` |
| BAM files (+ index) | `<outdir>/star_rsem/` (only with `save_align_intermeds: true`) |
| QC | `<outdir>/multiqc/star_rsem/multiqc_report.html` |
| provenance | `<outdir>/pipeline_info/` - re-run `bulkRNAseq-main-locate-input-data` to refresh the record |

Then tell the analyst what was produced, where, and how much disk the work directory is holding. The work
directory is only deleted on their explicit say-so, and deleting it disables `-resume`.

## Project GSE140291 plan (prepared 2026-12-12, not yet run)

| item | value |
|---|---|
| species | *Mus musculus* |
| reference | Ensembl GRCm39 release-105 (decided 2026-12-12): `/flask/reference/Genomics/babs_nfcore/genomes/mus_musculus/ensembl/GRCm39/genome/genome.fa`, `/flask/reference/Genomics/babs_nfcore/genomes/mus_musculus/ensembl/GRCm39/annotation/release-105/gtf/Mus_musculus.GRCm39.105.gtf`, prebuilt `/flask/reference/Genomics/babs_nfcore/genomes/mus_musculus/ensembl/GRCm39/index/rsem_star/release-105`; check readability in the preflight. Original analysis: GRCm38 (paper release-86, GEO release-89) |
| samplesheet | `design/GSE140291.nfcore_samplesheet.csv`, 32 samples in design order, names = `sample.id` (`Bern_ColNeg_1` ... `Crick_SiPos_4`), `fastq_1` = `data/fastq/by_sample/<sample.id>.fastq.gz` (resolved to `data/fastq/raw/<SRR>.fastq.gz`), `fastq_2` empty, `strandedness: auto` |
| input scale | 32 **single-end 76 bp** libraries (HiSeq 4000), 18-44 M reads each, 38.8 GB of FASTQ |
| params | `design/GSE140291.nfcore_params.yaml`: aligner `star_rsem`, `save_align_intermeds: true`, `save_reference: true` (layout: `templates/nfcore_params.yaml.template`) |
| job script | `scripts/bulkRNAseq-enteric-neuron/scripts_slurm/run_nfcore_rnaseq_GSE140291.sh` (from `scripts/run_nfcore_rnaseq.sh`) |
| launch dir | `<project>/workdir/nfcore_rnaseq` - results, logs, `work/`, `singularity_cache/`, `.nextflow_home/` |
| preflight | `scripts/preflight_nfcore.sh` before the first submission |

Lessons carried over from an earlier project (keep): the launch / work / cache directories must be on the canonical
path (see Gotchas), and `NXF_SINGULARITY_CACHEDIR` / `NXF_HOME` must point into the launch directory.

## Gotchas

The BABS GRCm39 `index/rsem_star/release-105` holds a `genome.fa` symlink into a retired `/camp` scratch path
that no longer resolves (checked 2026-12-12). The index itself is complete (STAR `SA`/`SAindex`/`Genome`, RSEM
`genome.seq`/`.ti`/`.grp`, built with `--sjdbOverhang 100`) and has been used with nf-core/rnaseq 3.26 when
`fasta:` points at the readable `GRCm39/genome/genome.fa` and `gtf:` at `release-105/gtf/Mus_musculus.GRCm39.105.gtf`.
Do not treat the dangling link as a preflight failure; do check that `fasta` and `gtf` are readable.

`--save_align_intermeds` is the difference between a run you can build coverage tracks from and one you cannot.
It is also the flag that makes the pipeline write a samplesheet with BAM paths, which allows a later re-run with
`--skip_alignment` instead of re-aligning.

A prebuilt `rsem_index` must contain the STAR index **and** the RSEM index in the same directory; half of it is a
run that fails after the first task.

The samplesheet must use the biological sample names. Letting the pipeline write LIMS ids means renaming columns
in every downstream table forever.

The launch and work directory must be the **canonical** path. On NEMO the project tree is reachable both as
`/nemo/stp/babs/working/<user>/projects/...` (a symlink into `/camp/.../Projects`) and as the real
`/nemo/stp/babs/working/<user>/Projects/...`. The symlink works on the login node and for reading inputs, but a
work directory underneath it does not resolve inside the task containers on the compute nodes, and every task dies
immediately with

```text
/bin/bash: line 1: cd: <work dir>: No such file or directory
bash: .command.run: No such file or directory
```

This killed the first submission of an earlier project within seconds (first task `FQ_LINT`). The job script now runs
`readlink -f` on the launch dir and switches to the canonical path itself, and the preflight warns when the path
given is not canonical. Input and reference paths may keep going through the symlink - only the launch, work and
cache directories matter.

The home filesystem on NEMO is 5 GB and is usually nearly full, far too small for the container images. `NXF_SINGULARITY_CACHEDIR` and `NXF_HOME` must point into the project launch directory, as the job script does; leaving them at their defaults fails hours into the run.

Lmod swaps two versions of the same module loaded in one shell. Testing `module load A/1` and `module load A/2` together tells you nothing about whether A/1 exists - load each in its own purged shell, and check `command -v` afterwards rather than the exit code.

The work directory grows to hundreds of GB for a run of this size. Put it under `workdir/`, never under `scripts/`, and never delete
it while a resume might still be wanted.

`-profile crick` supplies the Slurm executor and singularity settings from nf-core/configs; do not add a bespoke
executor configuration on top of it.

## Safety

- Read-only on the sequencing delivery and the reference tree; everything written goes to the project `workdir/`
  and the repo `design/`.
- No deletion: neither the work directory nor an old results folder is removed without the analyst asking.
- The head job runs on a compute node through `sbatch`; nothing heavy runs on a login node.
- The run is pinned (`-r`) and parameterised by a file, so it can be repeated exactly.

## Integration with Bio Orchestrator

Runs after `bulkRNAseq-main-create-design-file` (which supplies the design table the samplesheet is built from) and
before the QC and DGE chapters. When the run finishes, refresh the input-data record with
`bulkRNAseq-main-locate-input-data` so the report cites the new run. Slurm practicalities are governed by
`general-hpc-connection-skill`.

## Maintenance

Review when the pipeline version, the reference release or the Crick profile changes, and whenever the cluster
module names for Nextflow or Singularity change.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

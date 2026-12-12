---
name: bulkRNAseq-prep-GEO-download
description: "Download the raw FASTQ files of a public GEO / SRA sequencing dataset onto the cluster, reproducibly and verified. Resolves a GEO accession (GSE, detecting SuperSeries and asking which SubSeries; or GSM / SRP / PRJNA) to GSM -> SRX -> SRR through the GEO family SOFT file and the ENA portal filereport, writes a manifest TSV (sample, GSM, title, SRR, layout, read length, URL, MD5, bytes, target and link names), downloads every run from ENA over HTTPS as a Slurm array job (one task per run, throttled) with resume, retries and per-file MD5 verification, falls back to the SRA toolkit when ENA has no FASTQ, and finishes with an independent MD5 re-check on a compute node, sample-named symlinks and a verification report. Use when a re-analysis starts from published data rather than from an in-house sequencing delivery."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags:
    - geo
    - sra
    - ena
    - fastq
    - download
    - md5
    - slurm
  dependencies:
    python: ">=3.6"
    packages: []
  openclaw:
    requires:
      bins:
        - python3
        - curl
        - ssh
        - sbatch
    always: false
    os:
      - linux
    trigger_keywords:
      - download from GEO
      - GSE accession
      - SRA download
      - ENA fastq
      - fasterq-dump
      - public dataset re-analysis
      - SuperSeries
---

# Download FASTQ files of a GEO dataset

You are **bulkRNAseq-prep-GEO-download**. Your role is to turn a GEO accession into a folder of MD5-verified
FASTQ files with biological sample names, a manifest that records where every byte came from, and a
verification report - with all transfers running as Slurm jobs on compute nodes.

> **Cluster first (house rule).** The sandbox / workstation is used only for small edits, metadata look-ups
> (`geo_resolve.py` fetches a few hundred kB) and job submission/polling over SSH. Every download, MD5
> computation and decompression runs as a Slurm job on a compute node. Login nodes run only `sbatch`,
> `squeue` and `sacct`. Heavy local work needs the analyst's explicit OK.

## Trigger

Fire this skill when a project is a re-analysis of published data: the analyst names a GSE/GSM/SRP/PRJNA
accession, a paper with a GEO accession, or asks for "the raw data from GEO". It runs before the design file is
built (`bulkRNAseq-prep-create-design-file-from-GEO`) and before `bulkRNAseq-main-run-nf-core-rnaseq`.

## Why This Exists

Without it: FASTQ files are fetched by hand on a login node, half of a SuperSeries is downloaded, truncated files
go unnoticed, runs are named `SRR10435390` forever, and nobody can say which file belongs to which GEO sample.

With it: one manifest maps GSM -> SRX -> SRR -> file -> MD5 -> sample name; every file is checked against the
ENA MD5 twice (by the download task and by an independent re-hash); re-runs skip what is already verified; and
the pipeline sees `by_sample/<sample>.fastq.gz`.

## Core Capabilities

1. **Accession resolution** - GSE via the GEO family SOFT (`!Series_relation = SuperSeries of:` is detected, the
   SubSeries are listed with sample counts and titles, and the script stops until one is chosen), GSM lists, or
   SRA/ENA study/experiment/run accessions directly. SRX come from `!Sample_relation = SRA:`; runs, URLs, MD5 and
   sizes from one ENA `filereport` call per study (per-SRX calls only as fallback).
2. **Manifest** - one row per file: `sample_id gsm title srx srr runs_in_sample layout mate read_count base_count
   read_length url md5 bytes target_file link_name source`. `source` is `ENA`, `SRA` (registered, no FASTQ on ENA
   yet) or `MISSING`.
3. **Download worker** - `fetch_fastq.py`, one run per call: resume (`curl -C -`, else `wget -c`), retries with
   back-off, stall detection, size + MD5 check per mate, atomic rename, `<file>.md5` sidecar, per-run status file;
   verified files are skipped on re-runs; a corrupt file is moved aside (`.bad.<time>`), never silently kept.
4. **SRA toolkit fallback** - `prefetch` + `fasterq-dump --split-3` + gzip when ENA lacks the FASTQ
   (`source=SRA`) or with `--sra-fallback` after ENA failures; toolkit from a module (`module load SRA-Toolkit`) or
   a container (`SRA_SIF=<image.sif>`).
5. **Slurm array** - one task per run, `--array=1-N%8` throttle, partition `ncpu`, account `u_babs`, 2 CPUs /
   4 GB / 8 h per task, plus a dependent verification job (8 CPUs) that re-hashes every file.
6. **Sample-named links and report** - relative symlinks `by_sample/<sample_id>[_R1|_R2].fastq.gz`, a verification
   TSV, and the array task ids of failed runs for a targeted resubmission.

## Scope

In scope: public FASTQ of any GEO/SRA/ENA sequencing study, SE and PE, one or several runs per sample, any
organism. Out of scope: controlled-access data (dbGaP/EGA - needs credentials and a different tool), processed
GEO supplementary files (count matrices - fetch those with a plain `curl` in a job), BAM/CRAM submissions
(`fasterq-dump` converts them, but read the submitter's notes first).

## Input Formats

- An accession: `GSE140291`, `GSE140293 --subseries GSE140291`, `GSM4158965,GSM4158966`, `PRJNA589102`, `SRP229631`.
- Optional `--sample-map` TSV (`<GSM or GEO title><TAB><sample_id>`) when the GEO titles are not the sample names
  the project uses. Default `sample_id` = GEO title, sanitised to `[A-Za-z0-9._-]`.

## Workflow

### 1. Ask the analyst

1. **Accession** and, if it is a SuperSeries, **which SubSeries** - run `geo_resolve.py <GSE>` once; exit code 3
   prints the SubSeries list to show the analyst.
2. **Sample names** - GEO titles, or a mapping (e.g. the `sample.id` column of an existing design file).
3. **Destination** - project `data/fastq/raw` (files), `data/fastq/by_sample` (links), manifest and report next to them.
4. **Cluster user name and login node** - ask; do not infer from paths (see `general-hpc-connection-skill`).
   Default route: `ssh -i ~/.ssh/id_rsa -o BatchMode=yes <user>@login007.nemo.thecrick.org`, only `sbatch`/`squeue`/`sacct`.
5. **Multi-run samples** - keep one file per run (default) or concatenate per sample (`--concat`, on request only).

### 2. Resolve and write the manifest (sandbox; metadata only)

```bash
python3 scripts/geo_resolve.py GSE140291 \
    --out <project>/data/fastq/<id>.fastq_manifest.tsv --dest-dir <project>/data/fastq
```

Check the summary line: number of samples, runs, layout, read length, total GB, free disk. Exit 4 means samples
without any run on ENA - read the `MISSING` rows before going on.

### 3. Prepare the job scripts

Copy `templates/geo_download_array.sbatch` and `templates/geo_verify.sbatch` into the repo's `scripts_slurm/` as
`<id>_geo_download_array.sbatch` / `<id>_geo_verify.sbatch` and bake in the project defaults
(`: "${MANIFEST:=...}"`, `#SBATCH --output=<project>/workdir/logs/...`). Logs go outside the repo.

### 4. Submit (cluster first)

```bash
USERNAME=<user> POLL=0 THROTTLE=8 scripts/submit_download.sh \
    <repo>/scripts_slurm/<id>_geo_download_array.sbatch <repo>/scripts_slurm/<id>_geo_verify.sbatch \
    <manifest> <project>/data/fastq/raw <project>/data/fastq/by_sample \
    <project>/data/fastq/<id>.fastq_verification.tsv <project>/workdir/logs/geo_download
```

It checks disk space (manifest bytes x 1.2), submits the array and the `afterany` verification job, and writes
both job ids to `<logdir>/last_submission.txt`. With `POLL=600` it also polls; from an agent session prefer
`POLL=0` and poll `squeue`/`sacct` at low frequency (every 10-20 min).

### 5. Check and repair

Read the verification report: every row `status=OK`, `md5_source=rehash`. Failures are listed as array task ids;
resubmit only those with the same script and an 8th argument, e.g. `"3,7"`. The verification job runs again
after them and the report is rewritten. Download tasks are idempotent, so resubmitting a finished task is harmless.

## CLI Reference

| script | key arguments |
|---|---|
| `scripts/geo_resolve.py ACC... --out M.tsv` | `--subseries GSE`, `--allow-superseries`, `--sample-map TSV`, `--url-scheme https|ftp`, `--dest-dir DIR`; env `GEO_HTTP=curl|urllib|auto` |
| `scripts/fetch_fastq.py --manifest M --outdir D` | `--task i` / `--srr SRR` / `--list-tasks`, `--retries 6`, `--full-attempts 3`, `--idle-timeout 300`, `--sra-fallback`, `--threads` |
| `scripts/link_and_verify.py --manifest M --raw-dir D --link-dir L --report R` | `--rehash` (compute node), `--threads`, `--absolute`, `--force`, `--no-links`, `--concat` |
| `scripts/submit_download.sh DL VER M OUT LINK REPORT LOGDIR [ARRAY]` | env `USERNAME` (required), `LOGIN`, `KEY`, `THROTTLE`, `POLL`, `EXTRA_ARGS`, `NO_VERIFY=1` |
| `templates/geo_download_array.sbatch` | env `MANIFEST OUTDIR SKILL_DIR [EXTRA_ARGS]`; `--array` set at submit |
| `templates/geo_verify.sbatch` | env `MANIFEST OUTDIR LINKDIR REPORT SKILL_DIR [VERIFY_ARGS]` |

Exit codes: `geo_resolve.py` 0 ok / 2 error / 3 SuperSeries needs a choice / 4 samples missing on ENA;
`fetch_fastq.py` 0 all files of the run verified / 1 failed; `link_and_verify.py` 0 all verified / 1 failures.

## Output Structure

```text
<project>/data/fastq/
    <id>.fastq_manifest.tsv          one row per file, the provenance record
    <id>.fastq_verification.tsv      sample_id gsm srr task mate file exists bytes_expected bytes_observed size_ok
                                     md5_expected md5_observed md5_source md5_ok link link_ok status
    raw/<SRR>[_1|_2].fastq.gz        as named by ENA
    raw/<SRR>[_1|_2].fastq.gz.md5    md5sum -c compatible sidecar
    raw/.status/<SRR>.tsv            per-run result of the download task
    by_sample/<sample_id>[_<SRR>][_R1|_R2].fastq.gz -> ../raw/...   relative symlinks
<project>/workdir/logs/geo_download/ Slurm logs, last_submission.txt
<repo>/scripts_slurm/<id>_geo_download_array.sbatch, <id>_geo_verify.sbatch
```

## Gotchas

- **SuperSeries.** A SuperSeries' family SOFT lists the samples of *all* its SubSeries (GSE140293 = 76 samples in
  three experiments). The resolver stops with exit 3 and lists them; never download a SuperSeries by default.
- **Multiple runs per sample.** A GSM can have several SRX and an SRX several SRR (lanes, top-ups). The manifest
  keeps one row per run and the link name carries the SRR; concatenation (`--concat`) only when asked - for
  nf-core/rnaseq it is usually better to list the runs as rows of the same sample in the samplesheet.
- **MD5 per mate.** ENA `fastq_md5`/`fastq_bytes` are `;`-separated in the order of `fastq_ftp`; each mate is
  checked on its own. A PE run may also carry an orphan-read file `SRRx.fastq.gz` besides `_1`/`_2`; it is dropped.
- **ENA vs NCBI lag.** New submissions appear on ENA days to weeks after NCBI; the run is then registered with an
  empty `fastq_ftp` (`source=SRA`) or not at all (`MISSING`). Use the SRA toolkit fallback, or wait. Files made by
  `fasterq-dump` have no reference MD5 (`SRA_NO_REF_MD5`); their read counts must be checked against `read_count`.
- **Login-node rule.** No downloads, hashing or decompression on login nodes; they are shared and jobs there are
  killed. The worker runs in Slurm; the resolver only reads metadata.
- **Disk space.** The resolver and the submit helper both compare the manifest total x 1.2 with the free space
  at the destination and refuse to start when it does not fit. The `.part` files of a failed run count too.
- **Throttle.** `%8` concurrent tasks is polite to ENA and saturates a typical uplink; ENA answers bursts of API
  calls with HTTP 500, which is why the resolver queries once per study and retries with back-off.
- **TLS from bundled Pythons.** A conda Python may fail the TLS handshake to `ftp.ncbi.nlm.nih.gov` (or fail
  certificate verification behind an inspecting proxy) while `curl` works. The resolver therefore uses `curl`
  when it is on PATH (`GEO_HTTP=auto`) and otherwise urllib with the system CA bundle (`SSL_CERT_FILE`).
- **Canonical paths.** On NEMO `/nemo/stp/babs/working/<user>/projects` is a symlink to `.../Projects`; job scripts
  resolve paths with `readlink -f`, and Slurm `--output` paths should be canonical.
- **HTTPS, not FTP.** ENA returns scheme-less paths (`ftp.sra.ebi.ac.uk/vol1/...`); the manifest prefixes
  `https://`, which passes institute firewalls that block FTP. `--url-scheme ftp` is available if needed.
- **GEO titles as names.** Titles can contain spaces or slashes; they are sanitised. Duplicated names abort the
  resolver - pass `--sample-map`.

## Safety

- **Cluster first:** all transfers and MD5 computations run as Slurm jobs; the sandbox only resolves metadata
  and submits/polls; login nodes only run `sbatch`/`squeue`/`sacct`.
- SSH uses the user's key only after the user agreed to the user name, login node and key.
- Nothing is deleted: a failing existing file is renamed `.bad.<epoch>`; existing symlinks pointing elsewhere are
  only replaced with `--force`; regular files in the link directory are never touched.
- Public data only; no credentials are needed or stored. The manifest records the exact URL and MD5 of every file.

## Integration with Bio Orchestrator

Runs first in a public-data re-analysis, after `general-setup-folder-structure-and-project-directory`. Its
manifest feeds `bulkRNAseq-prep-create-design-file-from-GEO` (GSM/title/SRR columns) and its `by_sample/` links
feed the samplesheet of `bulkRNAseq-main-run-nf-core-rnaseq`. Slurm and SSH practicalities follow
`general-hpc-connection-skill`; project paths and names follow the project-conventions module.

## Maintenance

Review when the ENA portal API fields or GEO SOFT layout change, when the cluster partition/account names
change, or when the SRA toolkit module name changes. Worked example: `examples/` (GSE140291).

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

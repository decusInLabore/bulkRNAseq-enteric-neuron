# bulkRNAseq-prep-GEO-download

Download the raw FASTQ files of a public GEO/SRA dataset onto the cluster: resolve GSE (SuperSeries detected,
SubSeries chosen) -> GSM -> SRX -> SRR via the GEO family SOFT and the ENA filereport, write a manifest, download
every run from ENA over HTTPS as a throttled Slurm array (resume, retries, MD5 per file, SRA toolkit fallback),
re-hash on a compute node, link files to sample names and write a verification report. Rules: `SKILL.md`.

**Cluster first:** the sandbox only resolves metadata and submits/polls; downloads and hashing run in Slurm;
login nodes run only `sbatch`/`squeue`/`sacct`.

| file | purpose |
|---|---|
| `SKILL.md` | rules, workflow, gotchas |
| `scripts/geo_resolve.py` | accession -> manifest TSV (stdlib only) |
| `scripts/fetch_fastq.py` | one run: resumable download + MD5 per mate (array task body) |
| `scripts/link_and_verify.py` | MD5 re-check, `by_sample/` symlinks, verification TSV, failed task ids |
| `scripts/submit_download.sh` | disk check, `sbatch` array + dependent verify job over SSH, optional polling |
| `templates/geo_download_array.sbatch` | Slurm array template (ncpu, u_babs, 2 CPU, 4 GB, 8 h) |
| `templates/geo_verify.sbatch` | dependent verification job template |
| `examples/` | GSE140291 manifest excerpt, commands and project job scripts |

```bash
python3 scripts/geo_resolve.py GSE140291 --out data/fastq/GSE140291.fastq_manifest.tsv --dest-dir data/fastq
USERNAME=<user> POLL=0 scripts/submit_download.sh DL.sbatch VERIFY.sbatch MANIFEST RAW BY_SAMPLE REPORT LOGDIR [failed task ids]
```

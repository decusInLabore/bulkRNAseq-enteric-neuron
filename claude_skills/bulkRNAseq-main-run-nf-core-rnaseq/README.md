# bulkRNAseq-main-run-nf-core-rnaseq

Run nf-core/rnaseq for a bulk RNA-seq project on the Crick NEMO cluster: ask for species and reference, check the
reference files are readable, build the samplesheet from the project design table in the biological sample names,
write a params file, and submit a Slurm head job that publishes BAM files as well as counts and TPMs.
Rules: `SKILL.md`.

| file | purpose |
|---|---|
| `SKILL.md` | the rules, including the GSE140291 plan |
| `scripts/build_nfcore_samplesheet.py` | samplesheet from `design.table.txt` + the FASTQ folder, in design order |
| `scripts/preflight_nfcore.sh` | pre-submission check: modules, every referenced path, FASTQ, disk, `sbatch --test-only` |
| `scripts/run_nfcore_rnaseq.sh` | Slurm head job: modules, NXF environment, params-path check, `nextflow run` |
| `templates/nfcore_params.yaml.template` | the parameter file layout |

```bash
python scripts/build_nfcore_samplesheet.py --design <repo>/design/design.table.txt \
    --fastq-dir <run>/fastq --out <repo>/design/<id>.nfcore_samplesheet.csv
sbatch run_nfcore_rnaseq_<id>.sh
```

`save_align_intermeds: true` in the params file is what publishes the BAM files.

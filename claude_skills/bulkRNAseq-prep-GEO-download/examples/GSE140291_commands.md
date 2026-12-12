# Worked example: GSE140291 (prepared 2026-12-12)

GSE140291 ("enteric neurons from mice housed at the Crick and in Bern") is a **SubSeries** of the SuperSeries
GSE140293 ("AhR signalling in enteric neurons"; SubSeries GSE140290 n=28, GSE140291 n=32, GSE140292 n=16).
BioProject PRJNA589102, SRA SRP229631. 32 GSM, one SRX and one SRR each (SRR10435390..SRR10435421),
single-end 76 bp, HiSeq 4000, 38.78 GB on ENA. GEO titles (e.g. `Bern_ColNeg_1`) are the sample ids.

```bash
P=/nemo/stp/babs/working/boeings/projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
R=$P/scripts/bulkRNAseq-enteric-neuron
M=$R/claude_skills/bulkRNAseq-prep-GEO-download

# 1. what is in the SuperSeries (exit 3, lists SubSeries); then the manifest for the chosen SubSeries
python3 $M/scripts/geo_resolve.py GSE140293 --out /dev/null
python3 $M/scripts/geo_resolve.py GSE140291 --out $P/data/fastq/GSE140291.fastq_manifest.tsv --dest-dir $P/data/fastq
#   -> samples 32, ENA filereport PRJNA589102: 32 runs, layout SINGLE, read_length 76, total 38.78 GB

# 2. submit the array (32 tasks, 8 at a time) + dependent re-hash/link/report job, over SSH
USERNAME=boeings POLL=0 THROTTLE=8 $M/scripts/submit_download.sh \
    $R/scripts_slurm/GSE140291_geo_download_array.sbatch $R/scripts_slurm/GSE140291_geo_verify.sbatch \
    $P/data/fastq/GSE140291.fastq_manifest.tsv $P/data/fastq/raw $P/data/fastq/by_sample \
    $P/data/fastq/GSE140291.fastq_verification.tsv $P/workdir/logs/geo_download

# 3. poll (low frequency), then read the report
ssh -i ~/.ssh/id_rsa -o BatchMode=yes boeings@login007.nemo.thecrick.org "sacct -j <array id>,<verify id> -X -P"
awk -F'\t' 'NR>1{n++; ok+=($17=="OK")} END{print n, ok}' $P/data/fastq/GSE140291.fastq_verification.tsv

# 4. only if tasks failed: resubmit exactly those (8th argument)
USERNAME=boeings POLL=0 $M/scripts/submit_download.sh ... "3,17"
```

Files: `GSE140291.fastq_manifest.head.tsv` (first rows of the manifest), and the two project job scripts
`GSE140291_geo_download_array.sbatch` / `GSE140291_geo_verify.sbatch` (templates with project defaults baked in).

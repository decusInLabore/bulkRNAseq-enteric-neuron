# bulkRNAseq-main-locate-input-data

Locate and document the input data of a bulk RNA-seq project before any analysis starts.

Ask the analyst three questions - where the primary sequencing files are, whether nf-core/rnaseq processed results
exist and where, and whether gene- or transcript-level quantification is used (default gene) - then read the
reference genome and annotation version, the samplesheet, the launch command, the tool versions and the paths to
the counts, TPM and BAM files out of the nf-core results folder and write them down. Rules: `SKILL.md`.

| file | purpose |
|---|---|
| `SKILL.md` | the rules, including the GSE140291 record plan |
| `scripts/capture_nfcore_provenance.py` | reads the delivery, writes the record + methods snippet + samplesheet copy |
| `templates/input_data.yaml.template` | layout of the input-data record |

```bash
python scripts/capture_nfcore_provenance.py --project-id GSE140291 \
    --primary   <.../primary_data/<run_folder>> \
    --processed <.../processed_data/<date>/rnaseq-results> \
    --level gene --outdir <repo>/design
```

# bulkRNAseq-main-deseq2-analysis

Differential expression for a bulk RNA-seq project, with DESeq2 called directly and results written in the
column names the bioLOGIC viewer parses. Rules: `SKILL.md`.

Each `comp_` column of the model table is fitted on its own samples (Wald, reference level taken from the `2_`
tag), each `LRT_` column gets a likelihood-ratio test against `~ 1`, fold changes are shrunken, and the job
asserts the full expected column list before writing anything.

| file | purpose |
|---|---|
| `SKILL.md` | the rules and the column contract in short form |
| `scripts/deseq2_analysis.R` | the analysis: filtering, per-comparison Wald fits, LRTs, VST, PCA, per-gene PC regression, wide table |
| `scripts/run_deseq2.sh` | the Slurm wrapper that runs it inside the project container |
| `templates/viewer_column_contract.md` | the full column contract, read from a project already in the viewer |
| `examples/` | the parameter record and session info of a real run (`example.*`) |

```bash
sbatch run_deseq2_<project_id>.sh
```

Outputs land in `workdir/<book>/`: per-contrast tables, `.rnk` ranked lists, the wide gene table, the
variance-stabilised matrix, PCA tables and a parameter record.

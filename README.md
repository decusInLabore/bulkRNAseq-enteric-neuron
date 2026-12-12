# bulkRNAseq-enteric-neuron

Re-analysis of GEO series **GSE140291** (SubSeries of GSE140293; Obata et al. 2020, *Nature* 578:284,
doi:10.1038/s41586-020-1975-8): nuclear RNA-seq of myenteric neurons (EGFP+, AAV9-CaMKII-EGFP-KASH) and
non-neuronal nuclei (EGFP-) from colon and small intestine of SPF C57BL/6 mice housed at the Francis Crick
Institute and at the University of Bern (32 libraries, single-end 76 bp, n = 4 per group).

Pachnis lab (Yuuki Obata); analysis Stefan Boeing, BABS, The Francis Crick Institute.

| folder | content |
|---|---|
| `claude_skills/` | skill modules; load `GSE140291-project-conventions` first |
| `design/` | design table, model table, metadata JSON, colour sheet |
| `analysis/` | Quarto book sources, one numbered folder per analysis |
| `scripts_slurm/` | Slurm job scripts |

Data, rendered reports and caches stay outside the repo in the project folder (`data/`, `workdir/`,
`html_local/`, `envs/`).

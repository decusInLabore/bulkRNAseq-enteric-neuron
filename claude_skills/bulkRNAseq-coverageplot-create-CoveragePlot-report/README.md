# bulkRNAseq-coverageplot-create-CoveragePlot-report

Orchestration guide for the coverage book (`analysis/<NN>_coverage_plots/`): gene list, module renv, per-gene
coverage from the BAMs, chapters, Slurm render and check, bioLOGIC tab, live check, delivery; the runner of each step,
order constraints, library-type adaptation and a transfer checklist. No code of its own; rules live in
`bulkRNAseq-coverageplot-preprocessing`, `bulkRNAseq-coverageplot-plotting`,
`bulkRNAseq-coverageplot-knockout-efficiency` (optional) and the house modules.

| file | purpose |
|---|---|
| `SKILL.md` | component modules, prerequisites, step table, book layout, library type, transfer checklist |

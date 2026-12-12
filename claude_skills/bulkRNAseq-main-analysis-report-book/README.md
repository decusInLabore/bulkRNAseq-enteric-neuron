# bulkRNAseq-main-analysis-report-book

The deliverable of a bulk RNA-seq analysis: a Quarto book and a Jupyter notebook beside it, both reading the
same precomputed tables, both rendered as Slurm jobs inside the project container. Rules: `SKILL.md`.

The chapters compute nothing. The heavy steps are separate jobs, so a render takes about a minute and a figure
can never disagree with the table beside it.

| file | purpose |
|---|---|
| `SKILL.md` | the rules: chapter set, legend convention, kernel setup, render, post-render checks |
| `scripts/render_book.sh` | Slurm render of the book inside the container |
| `scripts/run_notebook.sh` | execute the notebook with the project R kernel and export it |
| `scripts/setup_jupyter.sh` | project venv + IRkernel registration for containers without a jupyter client |
| `templates/_common.R` | paths, project records, colours, comparison helpers and the viewer link builders |
| `examples/GSE140291.analysis_spec.md` | the chapter map and report conventions planned for this project |

Legends carry a download link and, where the data are in the viewer, an interactive link. Counters run across
the whole book; delete the freeze cache before a full render so the numbering stays honest.

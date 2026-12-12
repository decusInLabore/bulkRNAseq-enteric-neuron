# bulkRNAseq-main-create-design-file

Collect every piece of project metadata once and write it down as three files that everything downstream reads:
`design.table.txt` (one row per library), `model.table.txt` (one row per DESeq2 comparison / LRT) and
`<project_id>.metadata.json` (everything that does not fit a table). Rules: `SKILL.md`.

Questions asked: lab, scientist, bioLOGIC project name + id, experiment title, experiment description, the sample
sheet linking LIMS ids to biological sample names (with `f_` / `LRT_` / `comp_` columns), the sample colour scheme
(optionally reused from a previous study), and whether the analysis starts from FASTQ or from a count matrix.

| file | purpose |
|---|---|
| `SKILL.md` | the rules, including the GSE140291 worked example |
| `scripts/create_design_files.py` | builds design table, model table and metadata JSON from the sample sheet + answers |
| `scripts/prepare_count_matrix.py` | count-matrix start: copy, rename LIMS ids to sample names, re-order, save as `rsem.count.txt` / `dfTPM.txt` |
| `templates/answers.json.template` | the questions as a fill-in file |
| `templates/design.table.txt.template`, `templates/model.table.txt.template` | column layouts |

```bash
python scripts/create_design_files.py --base data/metadata/base.data.txt \
    --meta <repo>/design/GSE140291.answers.json --outdir <repo>/design
```

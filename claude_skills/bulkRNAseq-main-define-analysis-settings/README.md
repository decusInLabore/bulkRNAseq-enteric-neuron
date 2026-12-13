# bulkRNAseq-main-define-analysis-settings

Settle the analysis settings of a bulk RNA-seq project in one pass, after the input data are located and the
design file is built, and write them to `design/<project_id>.analysis.settings.json`. Rules: `SKILL.md`.

Read from the pipeline instead of asked: strandedness (the pipeline's own strand check), raw read length,
paired end, quantification level, the counts and TPM files, species and annotation release, and the comparison
and LRT names from the model table.

Asked of the analyst: DE engine, model and covariates; significance thresholds; number of top variable genes;
genes of interest; an optional timecourse column and units; the viewer and figure display labels; whether a
bioLOGIC viewer is wanted and into which database; and the tissue, collection and manuscript details the
methods section needs.

| file | purpose |
|---|---|
| `SKILL.md` | the rules and the question list |
| `scripts/create_analysis_settings.py` | builds the record from the existing design records, the pipeline output and the analyst's answers |
| `templates/settings.answers.json.template` | the questions as a fill-in file |
| `templates/analysis.settings.json.template` | the layout of the record |

```bash
python scripts/create_analysis_settings.py --project-id <ID> \
    --metadata <repo>/design/<ID>.metadata.json --model <repo>/design/model.table.txt \
    --input-data <repo>/design/<ID>.input_data.yaml --results-dir <nf-core results> \
    --answers <repo>/design/<ID>.settings.answers.json --outdir <repo>/design
```

Anything neither readable nor answered is written `ASK`, and the script lists what is still open.

Internal connection details never go into the repository; they live in the untracked local config. When they are missing, ASK THE USER (internal BABS analyst) for them - never guess, search other projects or hard-code. The record stores `"LOCAL_CONFIG"` for `db_host` / `db_port` / `db_user` plus
`"local_config": "envs/local_connections/biologic_db.local.json"`; see `bulkRNAseq-main-build-biologic-website/README.md`.

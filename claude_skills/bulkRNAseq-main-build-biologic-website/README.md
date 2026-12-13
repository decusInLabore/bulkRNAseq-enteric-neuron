# bulkRNAseq-main-build-biologic-website

Publishes a finished bulk RNA-seq analysis on bioLOGIC: five data tables in the viewer's column contract (incl. the
RSEM count table for the report's R download), project gene sets, settings JSON, experiment / Report / users /
permissions rows, the read-only R account, and the web folder (tabs, GitHub tab by default). Links in the report are
checked against the built tables before upload and over HTTP afterwards; every database change is logged with its
undo statement. See `SKILL.md`. Project driver: `scripts_slurm/biologic_website_<id>.R` (from `templates/`).

## Internal connection details (not in this repository)

**Rule:** Internal connection details never go into the repository; they live in the untracked local config. When they are missing, ASK THE USER (internal BABS analyst) for them - never guess, search other projects or hard-code.

The bioLOGIC database host, port, DB user and the path of the password file are internal to the Crick and are not
stored in this (public) repository. The settings record (`design/<id>.analysis.settings.json`) carries
`"db_host"/"db_port"/"db_user": "LOCAL_CONFIG"` and `"local_config": "envs/local_connections/biologic_db.local.json"`
(project-relative, outside the repository). Every connecting script resolves the values with one resolver:
`scripts/biologic_connection.R` (`bl_connection(settings, project_root)`, `bl_db_connect()`; copied unchanged to
`bulkRNAseq-main-category-enrichment/scripts/`) or `scripts/biologic_connection.py` (same logic). Explicit,
non-placeholder values in the settings win; otherwise the local config is read; if it is missing, the script stops
and says what to ask for.

**Re-purposing this code as an internal BABS user:** ask the analyst for the four values, then

```bash
mkdir -p <project>/envs/local_connections && chmod 700 <project>/envs/local_connections
cat > <project>/envs/local_connections/biologic_db.local.json <<'EOF'
{"db_host": "<bioLOGIC DB host>", "db_port": 0, "db_user": "<DB user>", "pwd_file": "<path of the password file>"}
EOF
chmod 600 <project>/envs/local_connections/biologic_db.local.json
python scripts/biologic_connection.py --settings <repo>/design/<id>.analysis.settings.json --project-root <project>
```

The last line only reports which keys resolved and from where (never the values); the read-only database test is
`scripts_slurm/run_probe_category_db_<id>.sh` (Slurm, SELECT/SHOW only). In this project an internal-only handover
note sits beside the local config (`envs/local_connections/INTERNAL_HANDOVER.md`, mode 600, never tracked, never copied
to reports, the website or the delivery folder).

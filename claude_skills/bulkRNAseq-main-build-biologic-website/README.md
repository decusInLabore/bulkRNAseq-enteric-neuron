# bulkRNAseq-main-build-biologic-website

Publishes a finished bulk RNA-seq analysis on bioLOGIC: five data tables in the viewer's column contract (incl. the
RSEM count table for the report's R download), project gene sets, settings JSON, experiment / Report / users /
permissions rows, the read-only R account, and the web folder (tabs, GitHub tab by default). Links in the report are
checked against the built tables before upload and over HTTP afterwards; every database change is logged with its
undo statement. See `SKILL.md`. Project driver: `scripts_slurm/biologic_website_<id>.R` (from `templates/`).

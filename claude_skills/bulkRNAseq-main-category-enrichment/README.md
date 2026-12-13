# bulkRNAseq-main-category-enrichment

Enrichment against the gene categories the bioLOGIC viewer itself holds, so every category in the report links
to its interactive view. Rules: `SKILL.md`.

The project GMT is keyed by `cat_id` (the `cat_name` sits in the description field), so the enrichment output
carries everything a link needs. Hypergeometric tests run on the significant gene lists, fGSEA on the ranked
lists using the Wald statistic.

| file | purpose |
|---|---|
| `SKILL.md` | the rules, the database layout, and how to read an over-broad enrichment result |
| `scripts/biologic_connection.R` | the connection resolver `bl_connection()` (identical copy of the website module's; untracked local config) |
| `scripts/build_project_gmt.R` | exports the chosen collections into the project GMT and a category index |
| `scripts/enrichment.R` | hypergeometric and fGSEA, with the cat_id kept in every row |
| `scripts/run_build_gmt.sh`, `scripts/run_enrichment.sh` | the Slurm wrappers |
| `examples/` | the export and enrichment parameter records of a real run (`example.*`) |

The database port is **not** the MySQL default; host, port, DB user and password file come from the untracked
local config via `bl_connection()`, never from the repository. A refused connection usually means the wrong port,
not a dead server.

Internal connection details never go into the repository; they live in the untracked local config. When they are missing, ASK THE USER (internal BABS analyst) for them - never guess, search other projects or hard-code. See `bulkRNAseq-main-build-biologic-website/README.md`.

# bulkRNAseq-programs-decoupler

Shared infrastructure for pathway (PROGENy) and transcription-factor (CollecTRI, DoRothEA) activity inference
with decoupleR on bulk RNA-seq results. Rules: `SKILL.md`. Resource-specific chapters:
`bulkRNAseq-programs-PROGENy-signaling`, `bulkRNAseq-programs-CollecTRI-DoRothEA`.

**Cluster first:** the renv build and the resource fetch are Slurm jobs; there is no sandbox / login-node
fallback for the download - if compute nodes cannot reach OmniPath, stop and ask the analyst. All OmnipathR
downloads go to `workdir/<book>/omnipath_cache/` (never `~`) and are removed by the cleanup step at the end;
the resource TSVs + provenance in `workdir/<book>/resources/` are kept. OmnipathR is pinned to GitHub
`saezlab/OmnipathR@2868244da3538b5ae31a04230967c9af7bd6d7f5` (master of 2026-11-26, v4.1.3; renv shows it as `2868244d`): the Bioconductor 3.22 release cannot fetch mouse resources (SKILL.md Gotchas).

| file | purpose |
|---|---|
| `SKILL.md` | resources and organism, cache + provenance, gene universe and minsize, inputs, methods, BH, sign and reporting rules, gotchas |
| `scripts/decoupler_helpers.R` | `dcp_*` functions: resources (fetch / cache / refresh), provenance, network cleaning, coverage, input builders, `dcp_run()` |
| `scripts/fetch_resources.R` | fetch-once driver: cache, provenance JSON, coverage tables, smoke test (`DCP_*` environment) |
| `scripts/setup_renv_module.sh` | Slurm template: module renv linked to the shared renv cache, `renv.lock` |
| `scripts/run_fetch_resources.sh` | Slurm template: `MODE=fetch` (default) / `cache` / `refresh` |
| `scripts/cleanup_omnipath_cache.sh`, `scripts/run_cleanup_omnipath_cache.sh` | **last step**, only when the module is complete (book rendered, check_report PASSED, published, `PUBLISHED=yes`): lists then deletes the raw OmniPath cache in `workdir/<book>/omnipath_cache/` (cache + files >= 50 MB; dry run by default, `DRY_RUN=0` deletes), refuses paths outside it, keeps `resources/`, logs to `omnipath_cache_cleanup.log` |
| `templates/` | book scaffold: `_quarto.yml`, `_common.R`, overview qmd, rpy2 notebook |
| `examples/` | provenance and coverage summary of a real run |

Placeholders in the templates: `@@PROJECT@@ @@PROJECT_ID@@ @@REPO@@ @@BOOK@@ @@DE_BOOK@@ @@ORGANISM@@ @@ACCOUNT@@
@@IMAGE@@ @@RENV_CACHE_ROOT@@ @@MAIN_QMD@@ @@SUBTITLE@@ @@STYLE_PREFIX@@ @@AUTHOR_FOOTER@@ @@GITHUB_REPO@@ @@COLOUR_NOTE@@`.

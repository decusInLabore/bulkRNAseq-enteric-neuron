---
name: bulkRNAseq-main-category-enrichment
description: "Gene category enrichment for a bulk RNA-seq project against the categories held in the bioLOGIC category database, so that every enriched category in the report links to its interactive view. Exports the collections a project needs into a project GMT whose set identifier is the cat_id, then runs hypergeometric tests on the significant gene lists and fGSEA on the ranked lists, keeping the cat_id in every result row. Covers the database connection, the set-size limits, the choice of ranking statistic, and how to tell a real enrichment result from a redundancy artefact."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, gsea, fgsea, hypergeometric, gene-categories, biologic]
  dependencies: {python: ">=3.8", packages: []}
  openclaw:
    requires: {bins: [Rscript, sbatch]}
    always: false
    os: [linux]
    trigger_keywords: [GSEA, fgsea, enrichment, gene categories, hypergeometric, cat_id, gmt]
---

# Category enrichment against the viewer's own categories

You are **bulkRNAseq-main-category-enrichment**. Your role is to answer "what do the affected genes have in common"
using the same gene categories the data viewer displays, so that a category named in the report is one click
away from its interactive view.

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: `scripts/run_build_gmt.sh` then `scripts/run_enrichment.sh`. The sandbox / login node only edits files, looks up metadata and submits / polls jobs.

## Trigger

Fire when differential expression results exist and the report needs enrichment, or when a category link in a
report does not resolve. Do not fire for the differential expression itself (`bulkRNAseq-main-deseq2-analysis`).

## Why This Exists

Without it: enrichment runs against a downloaded MSigDB file whose set names mean nothing to the viewer, and
every category in the report is a dead end.

With it: the categories come from the viewer's own database with their identifiers attached, the enrichment
tables carry those identifiers, and the report links straight into the category view.

## The database

| item | value |
|---|---|
| database | `reference_categories_db_new` |
| gene lists | `mgi_symbol` / `hgnc_symbol`, semicolon separated, one row per category |
| key columns | `cat_id`, `cat_name`, `cat_type`, `cat_item_size` |
| per-project copy | `<lab>_data.<project_id>_cat_reference_db_table` once the project is uploaded |

**The port is not the MySQL default.** Host, port, DB user and the password file are resolved by
`bl_connection()` (`scripts/biologic_connection.R`, an identical copy of the website module's resolver) from the
untracked local config named in the settings record (`biologic$local_config`); the database name comes from this
module and the settings. Read the password from the file the local config names and never print, log or write it.
If a connection is refused, check the port before concluding that the database is down.

**Internal connection details never go into the repository; they live in the untracked local config. When they are missing, ASK THE USER (internal BABS analyst) for them - never guess, search other projects or hard-code.** (setup: `bulkRNAseq-main-build-biologic-website/README.md`).

## Building the project GMT

Export the collections the project needs into one GMT whose **first field is the `cat_id`** and whose
description field is the `cat_name`. This is the whole trick: the enrichment output then carries the
identifier needed for the link, and no second lookup is required.

Keep sets between 5 and 2000 genes at export, and between 15 and 500 at test time. For a mouse study a
defensible default is hallmarks, KEGG, REACTOME, biocarta, the canonical pathways, GO BP/MF/CC, TF targets and
the relevant lab category tables.

## Running the tests

- **Hypergeometric** on the significant genes of a comparison, separately for up, down and both, with the
  universe set to the genes tested in that comparison. A comparison with no significant genes produces no
  test; say so rather than omitting the comparison.
- **fGSEA** on the ranked list. Rank by the **Wald statistic**, which weights each gene by how well its change
  is measured. Keep a second ranking on the shrunken fold change as a comparison column; if the two disagree
  wildly, the ranking is doing the work rather than the biology.

## Reading the result honestly

A run over several thousand overlapping categories routinely calls a quarter of them significant. That is not
a bug and not usually a discovery:

1. the collections overlap heavily, so one signal is counted many times;
2. a coordinated shift across hundreds of genes is exactly what GSEA is built to detect.

Report the breadth explicitly (how many sets tested, how many at the report threshold, how many at a stricter
one such as padj < 0.01 with |NES| > 2), order the tables by effect size rather than by p-value, and let the
reader see the distribution in a diagnostic plot.

## Output

```text
workdir/<book>/categories/<project_id>.projectGmtFile.gmt     set id = cat_id, description = cat_name
workdir/<book>/categories/<project_id>.category_index.tsv     cat_id, cat_name, cat_type, collection, size
workdir/<book>/enrichment/fgsea_<comp>.tsv                    NES, padj, leading edge, cat_id
workdir/<book>/enrichment/hypergeometric_<comp>_<dir>.tsv     overlap, fold enrichment, padj, cat_id
workdir/<book>/enrichment/enrichment_parameters.json
```

## Link building and verification

| view | URL |
|---|---|
| category (gene-set heatmap) | `https://<viewer>/<project_id>/category-view/<cat_id>` |
| MA plot, gene set highlighted | `https://<viewer>/<project_id>/scatterplot?x_axis=contrast_<n>_lg2BaseMean_<comparison>&y_axis=contrast_<n>_logFC_<comparison>&cat_id=<cat_id>` |
| volcano plot, gene set highlighted | `https://<viewer>/<project_id>/scatterplot?x_axis=contrast_<n>_logFC_<comparison>&y_axis=contrast_<n>_lg10p_<comparison>&cat_id=<cat_id>` |
| gene | `https://<viewer>/<project_id>/gene-view?gene=<symbol>` |

The MA / volcano axes are columns of the viewer column contract
(`bulkRNAseq-main-deseq2-analysis/templates/viewer_column_contract.md`) and are the same axes the differential
expression chapter uses for its MA and volcano links; `&cat_id=` highlights the genes of that category.

### ESSENTIAL: three links on every GSEA result-table row

**Every row (gene set / category) of every GSEA result table - every comparison of the drop-down - carries three
links, in this order: (a) the interactive MA plot of that comparison with the gene set highlighted (`&cat_id=`),
(b) the interactive volcano plot of that comparison with the gene set highlighted (`&cat_id=`), (c) the heatmap of
the gene set (category view). A GSEA table without them is a defect**, not a style choice, and the chapter is not
finished until they are there.

- Build them with the book helpers, never by hand: `gsea_links(comparisonID, cat_ids)` in `_common.R` (it calls
  `view_scatter(x, y, cat_id = )` and `view_category()`), and render them as HTML anchors with `escape = FALSE`.
- Emit them **always**, not gated by the viewer status (`VIEWER_LIVE`); the chapter text states that they open once
  the viewer is published and are verified live at the website step (`check_links.py pre` checks every scatterplot
  `cat_id` against the category table; `check_links.py live` checks the HTTP status).
- The downloadable (Excel) GSEA tables carry the same three links as plain URL columns `url_MA`, `url_volcano`,
  `url_heatmap` for every set tested (not only the rows shown on the page).
- The chapter holds a **code-level assertion** that stops the render when any row lacks one of the three links or a
  link does not carry the row's own `cat_id` and the comparison's axes.

The gene view takes a **query parameter**; the path form returns 404. Verify a link shape against a project
already uploaded, not against the project being analysed: a link into a project that has not been uploaded
returns 404 or 500 whatever its shape. Record which links were verified and which could not be, and never
describe an unverified link as working.

## Gotchas

A category link rendered inside an interactive table is HTML-escaped by default and will appear as literal
markup; the table helper has to be told not to escape that column.

You will want to show the category name as the only link and leave the MA / volcano links out "because the viewer is
not live yet". Do not: the three links are emitted on every row regardless of the viewer status; a dead link before
publication is expected and is resolved at the website step, a missing link is a defect.

Set names and gene symbols belong to an annotation release. Symbols that were renamed between releases match
nothing, silently shrinking a category.

## Safety

- Read-only on the category database; the password is read from the file named in the local config and never echoed.
- Internal connection details never go into the repository; they live in the untracked local config. When they are missing, ASK THE USER (internal BABS analyst) for them - never guess, search other projects or hard-code.
- Writes only under `workdir/<book>/`.
- Every GSEA result-table row carries the MA, volcano (gene set highlighted via `cat_id`) and heatmap links; the
  render stops when one is missing.
- Runs as a Slurm job inside the project container, never on a login node.

### Checklist

- [ ] No internal connection details (DB host, port, DB user, password-file path) in any tracked file: settings carry `LOCAL_CONFIG` + `local_config`; every connecting script resolves them with `bl_connection()`; `git grep` for the host / port / password folder returns nothing.
- [ ] Every GSEA row has its three links; the render assertion passed.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

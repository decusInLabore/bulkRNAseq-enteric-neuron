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

**The port is not the MySQL default.** Read host, port, user and database from the project's analysis settings
record; read the password from the institute password file and never print, log or write it. If a connection
is refused, check the port before concluding that the database is down.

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
| category | `https://<viewer>/<project_id>/category-view/<cat_id>` |
| gene | `https://<viewer>/<project_id>/gene-view?gene=<symbol>` |

The gene view takes a **query parameter**; the path form returns 404. Verify a link shape against a project
already uploaded, not against the project being analysed: a link into a project that has not been uploaded
returns 404 or 500 whatever its shape. Record which links were verified and which could not be, and never
describe an unverified link as working.

## Gotchas

A category link rendered inside an interactive table is HTML-escaped by default and will appear as literal
markup; the table helper has to be told not to escape that column.

Set names and gene symbols belong to an annotation release. Symbols that were renamed between releases match
nothing, silently shrinking a category.

## Safety

- Read-only on the category database; the password is read from the institute file and never echoed.
- Writes only under `workdir/<book>/`.
- Runs as a Slurm job inside the project container, never on a login node.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

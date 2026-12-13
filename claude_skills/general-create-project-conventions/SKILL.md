---
name: general-create-project-conventions
description: "Orchestration guide for setting up a new BABS analysis project with the general-* modules and writing its project-conventions skill (<id>-project-conventions): folder structure, HPC connection, container / venv / renv / Jupyter + nbstripout, figure and sample-colour style, HTML report style (project css prefix, check_report.py), nf-metro process map, porting and neutralising the skill modules into the project repository, keeping internal connection details out of the repo, and the house-rule set a conventions skill must state (cluster first, plan and confirm, no old results, MA before volcano, all dots in PCA loadings, downloads in the bioLOGIC Report, GitHub_Repo button, resource cleanup). Use when starting a project or transferring an analysis to a new one. No analysis code of its own."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: project setup
  tags: [project-conventions, setup, reproducibility, house-style, orchestration, transfer]
  dependencies: {python: ">=3.10", packages: []}
  openclaw:
    requires: {bins: [sbatch, git]}
    always: false
    os: [linux]
    trigger_keywords: [new project, project conventions, set up project, port skills, house rules, transfer analysis]
---

# Setting up a project and writing its conventions skill

You are **general-create-project-conventions**. You chain the `general-*` modules into a project set-up and produce
the project's own `<id>-project-conventions` skill. The component modules own their rules; this file owns the order
and the house-rule checklist.

## Trigger

- A new analysis project starts, or an existing analysis is transferred to a new dataset / repository.
- The conventions skill of a project has to be written or brought up to date.

## Component modules

| role | module |
|---|---|
| project folder, default sub-folders, what belongs where | `general-setup-folder-structure-and-project-directory` |
| SSH to the login node, Slurm submission, preflight, job template | `general-hpc-connection-skill` |
| container image, Jupyter venv + rpy2, renv per book, nbstripout, `envs/` record | `general-reproducible-analysis-environment` |
| figure style, Crick palette, sample colour sheet, heatmap / MA / volcano conventions | `general-figure-and-sample-styles-skill` |
| Quarto book / page house style, numbered legends, css from templates, `check_report.py` | `general-html-report-style` |
| process-map chapter (first chapter, rendered last) | `general-nf-metro-dokumentation-skill` |

## Workflow

1. **Ask** for the project folder, project id, lab, scientist, analyst, GitHub repository (public or private) and the
   template project whose modules are ported. Never guess paths.
2. Folder structure (`general-setup-folder-structure-and-project-directory`): `envs/ workdir/ html_local/ data/
   scripts/`; repository in `scripts/<repo>/` with `analysis/ claude_skills/ design/ scripts_slurm/`. Use the
   canonical path, not a symlinked variant.
3. HPC (`general-hpc-connection-skill`): run its preflight (SSH key, account, partition, modules). From here on all
   compute is a Slurm job.
4. Environment (`general-reproducible-analysis-environment`): pin the container image; one renv per book, linked
   into the shared renv cache; the project Jupyter venv inside the container; nbstripout; write the `envs/` record.
5. Style (`general-figure-and-sample-styles-skill`, `general-html-report-style`): the sample colour sheet (one
   distinct hue per group, replicate shades); project css / scss built from the templates with the project prefix
   (`<id>.report.style.css`); logos; `report_authors.yml`.
6. Process map (`general-nf-metro-dokumentation-skill`): nf-metro venv and the spec for the main book.
7. Port the skill modules into `scripts/<repo>/claude_skills/`, then **neutralise** them: no names, paths, groups
   or repos of the template project; every module ships its own copies (no pointers to shared templates). Run the
   two greps from `claude_skills/README.md` (foreign project names; absolute paths) before every commit.
8. Write `claude_skills/<id>-project-conventions/` (`SKILL.md`, `README.md`, examples / templates of the design
   yaml) with the sections below, and list it first in `claude_skills/README.md`.
9. Repository hygiene: internal DB / server connection details never in tracked files - resolvers read an untracked
   local JSON (mode 600) under `envs/local_connections/`; a private handover note for internal users lives outside
   the repo. Secret-scan every commit (`git diff --cached --no-textconv`).

## What a project-conventions skill must state

1. Project identity: id, title, GEO / paper, lab, scientist, analyst, design summary, sample naming
   (`sample.id` vs run id), and the canonical folder.
2. Load order: "load at the start of every conversation", then the module table in run order with repo paths and
   what each governs; precedence (analyst > conventions > modules).
3. Workflow rules: plan first, confirm with the analyst, re-confirm on material change.
4. Design contract: the design file is the single source of truth; contrasts and LRTs listed; recorded-but-not-
   modelled factors named.
5. Fixed paths: workdir per book, html_local, outputs folder, web folder.
6. House rules (GSE140291 set - adopt, or record the analyst's deviation):
   - **cluster first**: no sandbox / login-node fallback for compute; every compute module names its runner;
   - **no old results**: recompute; never reuse an earlier analysis's tables;
   - thresholds as decided (GSE140291: padj < 0.05 only, no log2FC cut-offs or threshold lines);
   - **MA plot before every volcano plot**;
   - **PCA loadings plot shows all genes as dots** (no thinning of the centre);
   - result deck and Excel result table downloadable from the bioLOGIC Report section;
   - a **GitHub_Repo** tab / button on the bioLOGIC web folder (public or private repository - say which);
   - internal connection details never in the repo; ask the analyst before re-enabling them for an internal user;
   - large downloaded resources (e.g. the OmniPath cache) removed by a gated cleanup step once a module is published;
   - findings the analyst decides to keep out of the report (e.g. inferred sex) are recorded where they agreed.
7. Gotchas specific to the data (run order of accessions, CRLF design files, naming traps).
8. Open decisions, each with the date it was answered once settled.
9. The book list with the orchestration module of each: `bulkRNAseq-main-create-Main-Analysis-report`,
   `bulkRNAseq-coverageplot-create-CoveragePlot-report`, `bulkRNAseq-programs-create-Pathway-TF-Activity-report`.

## Transfer checklist

Copy this repository's `claude_skills/`, then change: project id and conventions skill name, folder and repo,
style prefix and logos, colour sheet, design / contrasts, the house-rule deviations the new analyst wants, the
neutralisation grep pattern (add this project's names). Delete project-only modules
(`bulkRNAseq-main-custom-chapter-*`).

## Gotchas

- Tool paths written into `.git/config` from inside the container (nbstripout `clean` / `textconv`) do not exist
  on the login node: notebook `git add` / `git diff` fail there. Register the filter with a path valid where git
  runs, or commit from inside the container.
- A symlinked project path (e.g. lower-case `projects/`) breaks inside the container; record the canonical path.
- Renaming the project folder leaves stale paths in modules; grep for the old name.

## Agent Boundary

Set-up and conventions only. Analysis steps: the three `*-create-*-report` orchestration modules.

## Maintenance

Update when a `general-` module or a house rule changes. Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk),
The Francis Crick Institute.

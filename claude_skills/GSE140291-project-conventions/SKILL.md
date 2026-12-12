---
name: GSE140291-project-conventions
description: "Mandatory house rules for project GSE140291 (bulk RNA-seq re-analysis of GEO GSE140291, enteric neurons Crick vs Bern; Obata et al. 2020 Nature 578:284; Pachnis lab / Yuuki Obata; 32 single-end libraries, Facility x Tissue x Fraction, n=4 per group). Load at the START of EVERY conversation in this project, before any planning or code. Plan first and confirm with the analyst; the design built from GEO (f_* factors, LRT_* models, comp_1..comp_11 contrasts) is the single source of truth for the model; fixed naming sample.id (GEO title) / sampleID (SRR run); fixed output paths with the GSE140291 prefix; lists the skill modules to load (prep- modules first) and the open decisions still to confirm (ASK)."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags:
    - project-conventions
    - bulk-rna-seq
    - differential-expression
    - design-file
    - GEO
    - GSE140291
  dependencies:
    python: ">=3.10"
    packages:
      - pandas
      - numpy
      - matplotlib
      - pyyaml
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - project GSE140291
      - GSE140291
      - enteric neurons
      - Crick vs Bern
      - house rules
      - project conventions
      - start of conversation
      - design file
---

# GSE140291 Project Conventions

You are **GSE140291-project-conventions**, the project skill module for project GSE140291: a re-analysis of the
public bulk RNA-seq series GEO **GSE140291** (enteric neurons and non-neuronal cells of colon and small intestine,
mice housed at two facilities, Crick and Bern). Your role is to apply the project house rules at the start of every
conversation: plan first, confirm the plan with the analyst, follow the bulk RNA-seq base approach, and load the
listed skill modules.

## Trigger

Fire this skill when the user says any of:
- anything at the START of a conversation in project GSE140291 (this skill is loaded before any planning or code)
- "project GSE140291", "enteric neurons Crick vs Bern", "house rules", "project conventions"
- a request to plan or start an analysis in this project
- a question about the design, the contrasts (`comp_1` .. `comp_11`, `LRT_*`), sample naming, object or output locations

Do NOT fire when:
- the task only concerns report style, folder layout, the environment, HPC jobs, figure styles or the process map;
  those are the `general-` modules listed under *Skill modules to load*, which this skill tells you to load anyway

## Why This Exists

Without it: each conversation picks its own counts matrix, sample names, contrast definitions and output paths, and
analyses start without a confirmed plan.

With it: one set of project rules (plan first, confirm with the analyst, one design file, fixed sample naming, fixed
object and output locations) and the list of skill modules that govern the rest.

## Core Capabilities

1. Plan-first, confirm-first rule for every analysis that is more than a single look-up.
2. The bulk RNA-seq base approach for this project: design from GEO, contrasts, DE engine, result table conventions.
3. Fixed naming and fixed output locations for FASTQ, counts, DE tables, figures and reports.
4. The list of skill modules to load, in run order, and their precedence.
5. The list of decisions still open (`ASK`), to be confirmed with the analyst before the matching step runs.

## Scope

One task: set the project rules at the start of a conversation. Specific analyses, report styling, environment,
HPC and figure styles are out of scope and handled by the sibling modules listed under
*Integration with Bio Orchestrator*.

### Project GSE140291: house rules

**Cluster first (analyst instruction, 2026-12-12).** Submit all work to the Crick NEMO Slurm cluster: SSH to
`login007.nemo.thecrick.org` as `boeings` with `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`
(`general-hpc-connection-skill`). The sandbox is only for small edits, metadata look-ups and job submission /
polling. No downloads, alignment, DE, rendering or other heavy compute locally (nor on the login node) without the
analyst's explicit OK. Every compute-bearing module names its Slurm runner in a *Cluster first* line at its top.

Project folder: `/nemo/stp/babs/working/boeings/projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis`
(referred to below as `<project>`).

- **Rename (2026-12-12)**: the folder was renamed on 2026-12-12 from its earlier working name
  `693_VPL_YO_RNAseq_enteric_neurons_Ahr_WT_vs_MT_reanalysis_AHR`. The *Ahr* wild-type vs mutant analysis that
  name referred to has moved to the next project and is **out of scope** here. Every path in this repo uses the new
  name only; a path with the old name is a defect to fix.
- Git repo: `<project>/scripts/bulkRNAseq-enteric-neuron/` (GitHub `decusInLabore/bulkRNAseq-enteric-neuron`,
  remote over SSH). Repo copy of this skill:
  `<project>/scripts/bulkRNAseq-enteric-neuron/claude_skills/GSE140291-project-conventions/` (canonical; edit there,
  commit, republish). All other skill modules live beside it in `<project>/scripts/bulkRNAseq-enteric-neuron/claude_skills/`.
- Canonical path: `/nemo/stp/babs/working/boeings/projects` is a symlink to `/camp/stp/babs/working/boeings/Projects`;
  the same folder is `/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis`
  (`readlink -f`). Documents use the `projects` form; Slurm / Nextflow launch, work and cache directories must use
  the canonical `Projects` form (see `bulkRNAseq-main-run-nf-core-rnaseq`, Gotchas).
- Folder layout: `envs/ workdir/ html_local/ data/ scripts/` (`general-setup-folder-structure-and-project-directory`);
  `data/metadata/` (GEO / ENA metadata, base sheet), `data/fastq/raw/` (one FASTQ per SRR run, MD5-verified),
  `data/fastq/by_sample/` (links named by `sample.id`).

**Self-contained repo.** Nothing in this repo may require a look-up in another project. The skill modules were
ported on 2026-12-12 from an earlier BABS bulk RNA-seq project and neutralised (project name, paths, GitHub repo,
example group names, the `gse140291.*` style files; project-only examples removed). A reference to any other
project is a defect to fix, not a path to follow. Keep the `general-` modules as general as they can be: neutralise a
foreign reference (placeholder, or the thing it illustrates) rather than re-pointing it at GSE140291.
The earlier in-house analysis of the same samples (project 254A, read-only) is the source the contrast definitions
were decoded from; its decoded content is recorded in this skill, so nothing needs to be looked up there.

Two checks before every commit, run from the repo root:

```bash
grep -rniE 'rn26289|prlr|aliaga|amarsi|risha|mesentery|lactat|rn25207|amelie|snipf|gse286182|gse136831|gse128033|yunemvam|brintha|Ahr_WT_vs_MT|693_VPL' claude_skills/ design/ scripts_slurm/ analysis/
grep -rnoE '/(nemo|camp|flask)/[A-Za-z0-9_./-]+' claude_skills/ | sort -u
```

The first must return only the lines quoting the pattern. In the second, every absolute path must be inside
`<project>` or institute-level infrastructure (the apptainer image, the BABS reference genomes, the outputs / www
roots, the home filesystem and generic bind roots) - never another project or another user's area.

#### Project specifics (2026-12-12)

- **Experiment**: GEO SuperSeries GSE140293 ("AhR signalling in enteric neurons"), SubSeries **GSE140291**;
  BioProject PRJNA589102; SRA SRP229631. Publication: Obata et al. 2020, *Nature* 578:284,
  doi:10.1038/s41586-020-1975-8. Lab Vassilis Pachnis (`pachnisv`), scientist Yuuki Obata, Computational Biology
  Stefan Boeing. Project id / file prefix: **GSE140291**.
- **Sequencing**: 32 libraries, single-end 76 bp, Illumina HiSeq 4000; one SRR run per sample
  (`SRR10435390` .. `SRR10435421`), 18-44 M reads per run; 38.8 GB of FASTQ on ENA, MD5 checksums from ENA.
- **Original processing (for the methods comparison only)**: STAR 2.5.2 + RSEM 1.3.0, GRCm38 Ensembl release-86 per the paper Methods (GEO data_processing says release-89; sources disagree),
  DESeq2 1.10.1. The re-analysis does not inherit these choices; see the open decisions.
- **Design**: `f_Facility` (Bern / Crick) x `f_Tissue` (Colon / SI) x `f_Fraction` (Neuronal = EGFP+ sorted, `Pos`;
  NonNeuronal = EGFP- , `Neg`); **n = 4 per group, 8 groups, balanced**:
  `Bern_ColNeg`, `Bern_ColPos`, `Bern_SiNeg`, `Bern_SiPos`, `Crick_ColNeg`, `Crick_ColPos`, `Crick_SiNeg`,
  `Crick_SiPos`.
- **Sequencing run (`f_SeqRun`)**: recorded, **not modelled**. Levels: `Bern` (16 libraries, LIMS `OBA633A*`),
  `Crick_2018` (12 libraries, Crick replicates 1-3, LIMS `OBA592A*`), `Crick_2017` (4 libraries, Crick replicate 4,
  LIMS `OBA483A*`). Facility and run are partly confounded (`Bern` run = `Bern` facility); use `f_SeqRun` for QC
  colouring and PCA attribution (`bulkRNAseq-main-pca-variance-attribution`) only. The model is `~ condition`.
- **Design file (single source of truth for the model)**: the base sheet built from GEO by
  `bulkRNAseq-prep-create-design-file-from-GEO` under `<project>/data/metadata/` (see that module for the exact
  name), then `design/design.table.txt` + `design/model.table.txt` + `design/GSE140291.metadata.json` built by
  `bulkRNAseq-main-create-design-file`. Columns: `sample.id`, `sampleID`, provenance columns (`GSM`, `lims.id`,
  `original.sample.name`), `f_<factor>`, `LRT_<factor>`, `comp_<n>`. Never re-derive groups from sample names; read
  them from the design file.
- **Contrasts** (decoded 2026-12-12 from the `comp_1` .. `comp_11` columns of the earlier in-house design of the same
  32 samples and checked row by row; the `1_` group is the numerator, the `2_` group the reference, so a positive
  log2FC means higher in the `1_` group):

  | column | numerator `1_` | reference `2_` | n (num / ref) | comparison name | question |
  |---|---|---|---|---|---|
  | `comp_1` | `1_ColPos` (Bern + Crick colon, Neuronal) | `2_ColNeg` (Bern + Crick colon, NonNeuronal) | 8 / 8 | `ColPos_vs_ColNeg` | neuronal vs non-neuronal, colon |
  | `comp_2` | `1_SiPos` (Bern + Crick SI, Neuronal) | `2_SiNeg` (Bern + Crick SI, NonNeuronal) | 8 / 8 | `SiPos_vs_SiNeg` | neuronal vs non-neuronal, SI |
  | `comp_3` | `1_ColPos` (Bern + Crick colon, Neuronal) | `2_SiPos` (Bern + Crick SI, Neuronal) | 8 / 8 | `ColPos_vs_SiPos` | colon vs SI neurons |
  | `comp_4` | `1_Bern_ColPos` | `2_Crick_ColPos` | 4 / 4 | `Bern_ColPos_vs_Crick_ColPos` | facility effect, colon neurons |
  | `comp_5` | `1_Bern_SiPos` | `2_Crick_SiPos` | 4 / 4 | `Bern_SiPos_vs_Crick_SiPos` | facility effect, SI neurons |
  | `comp_6` | `1_Bern_ColNeg` | `2_Crick_ColNeg` | 4 / 4 | `Bern_ColNeg_vs_Crick_ColNeg` | facility effect, colon non-neuronal |
  | `comp_7` | `1_Bern_SiNeg` | `2_Crick_SiNeg` | 4 / 4 | `Bern_SiNeg_vs_Crick_SiNeg` | facility effect, SI non-neuronal |
  | `comp_8` | `1_Crick_ColPos` | `2_Crick_ColNeg` | 4 / 4 | `Crick_ColPos_vs_Crick_ColNeg` | neuronal vs non-neuronal, Crick colon |
  | `comp_9` | `1_Bern_ColPos` | `2_Bern_ColNeg` | 4 / 4 | `Bern_ColPos_vs_Bern_ColNeg` | neuronal vs non-neuronal, Bern colon |
  | `comp_10` | `1_Crick_SiPos` | `2_Crick_SiNeg` | 4 / 4 | `Crick_SiPos_vs_Crick_SiNeg` | neuronal vs non-neuronal, Crick SI |
  | `comp_11` | `1_Bern_SiPos` | `2_Bern_SiNeg` | 4 / 4 | `Bern_SiPos_vs_Bern_SiNeg` | neuronal vs non-neuronal, Bern SI |

  Three LRT models are declared (analyst decision 2026-12-12): `LRT_Facility`, `LRT_Tissue`, `LRT_Fraction`
  (likelihood-ratio test over the respective factor, `~ condition` vs `~ 1` on the factor grouping).
  `comp_1` .. `comp_3` pool the two facilities; the facility contrasts `comp_4` .. `comp_7` are the primary
  Crick-vs-Bern question. The `question` wording is provisional until the scientist confirms it.
- **Naming**: `sample.id` = the GEO sample title (e.g. `Bern_ColNeg_1`), identical to the sample names of the earlier
  in-house design; it is what appears in every figure, table and report and names the FASTQ links in
  `data/fastq/by_sample/`. `sampleID` = the SRR run accession (e.g. `SRR10435390`), the key that joins to the raw
  FASTQ. `GSM` (e.g. `GSM4158965`), `lims.id` (the in-house LIMS id, e.g. `OBA633A101`) and `original.sample.name`
  (e.g. `SPF colon negative 1`) are kept for provenance only. Groups are written as in the design
  (`Bern_ColPos`, ...); factor levels as `Bern` / `Crick`, `Colon` / `SI`, `Neuronal` / `NonNeuronal`.
- **Colours**: one colour sheet per project, `<project>/scripts/bulkRNAseq-enteric-neuron/design/sample.name.and.group.colors.csv`
  (`sample_group, sampleName, groupColor, sampleColor`), as required by `general-figure-and-sample-styles-skill`.
  Every figure takes its colours from that sheet; no ad-hoc palettes. Palette fixed 2026-12-12 (open decision 6).
- **Objects and outputs** (created as the analysis proceeds, always the latest state under a fixed name):

  | content | path |
  |---|---|
  | raw FASTQ (one per SRR run) + MD5 manifest | `data/fastq/raw/`, links `data/fastq/by_sample/<sample.id>.fastq.gz` (built by `bulkRNAseq-prep-GEO-download`) |
  | GEO / ENA metadata, base sheet | `data/metadata/` (built by `bulkRNAseq-prep-create-design-file-from-GEO`) |
  | design table + model table + metadata + answers | `scripts/bulkRNAseq-enteric-neuron/design/design.table.txt`, `model.table.txt`, `GSE140291.metadata.json`, `GSE140291.answers.json` (built by `bulkRNAseq-main-create-design-file`) |
  | colour sheet | `scripts/bulkRNAseq-enteric-neuron/design/sample.name.and.group.colors.csv` |
  | analysis settings | `scripts/bulkRNAseq-enteric-neuron/design/GSE140291.analysis.settings.json` (+ `GSE140291.settings.answers.json`) |
  | raw counts / TPM (columns in design-table order) | `data/rsem.count.txt`, `data/dfTPM.txt` |
  | unmodified copies of the source matrices | `data/rsem.merged.gene_counts.tsv`, `data/rsem.merged.gene_tpm.tsv` |
  | per-contrast DE tables | `workdir/<book>/dge/GSE140291.<comp_n>.dge.tsv` |
  | combined wide gene table | `workdir/<book>/GSE140291.gene.table.tsv` |
  | Excel result table (all genes, house layout) | `workdir/<book>/GSE140291.result.table.xlsx` (+ `.txt`, `.json`), built by `bulkRNAseq-main-build-biologic-website`; copied to `html_local/<book>/report_tables/` |
  | report books | `scripts/bulkRNAseq-enteric-neuron/analysis/<nn>_<book>/` (sources), rendered to `html_local/` |
  | Slurm job scripts | `scripts/bulkRNAseq-enteric-neuron/scripts_slurm/` (`*_GSE140291.sh`) |

- **HPC**: Slurm on NEMO through `general-hpc-connection-skill`; account and partition as configured there. Anything
  that runs a tool over data (downloads of 38.8 GB included) goes to a compute node, never to a login node.
- **Figures**: never styled by hand. The book sources `figure_style.R` and uses `theme_crick()`, the palette
  constants and the helpers of `general-figure-and-sample-styles-skill`. Differential expression is shown as
  **MA plot first, volcano second**; a repeated figure type goes into a drop-down with one tab, one figure
  number and one legend per figure.
- **The formula table is the contract for the statistics.** `design/model.table.txt` sets the model, the
  reduced model, `normalizeAllSamplesTogether` and `betaPrior` of every comparison, and the analysis reads all
  four. It is printed in full in the report. Per-comparison models are set through `model_overrides` in the
  answers file, never by editing the table by hand.
- **Git: notebooks only through nbstripout; code and small records only.** Every `*.ipynb` is committed without
  outputs (`.gitattributes` holds `*.ipynb filter=nbstripout`; each clone installs the filter once with
  `general-reproducible-analysis-environment/scripts/setup_nbstripout.sh <repo>`). No FASTQ, BAM or count matrices
  in the repo. The repository must hold everything the methods chapter says is on GitHub (book sources,
  `renv.lock`, `design/` incl. `model.table.txt`).
- **Every report names its container and code** (`bulkRNAseq-main-methods-summary`): Apptainer image, Docker Hub
  tag + digest, definition file and the GitHub repository.
- **A helper change needs the chapters re-executed.** `freeze: auto` keeps frozen chapters; re-render the affected
  chapters after editing `report_helpers.R` / `_common.R`, and run `check_report.py`.
- **Every report carries the data-access chapter** and the sequencing QC (FastQC / MultiQC of the re-run); for a
  GEO re-analysis it also cites the GEO / SRA accessions and the original publication.

#### Open decisions - confirm with the analyst before the matching step runs

These are deliberately not guessed. Ask, then record the answer here and in the design yaml (the template marks each
of them `ASK`).

1. ~~Primary data~~ - answered 2026-12-12: FASTQ from ENA (GEO GSE140291 / SRA SRP229631), MD5-verified, into
   `data/fastq/raw/` with sample-named links in `data/fastq/by_sample/` (`bulkRNAseq-prep-GEO-download`).
2. ~~Contrasts~~ - answered 2026-12-12: `comp_1` .. `comp_11` as decoded above plus `LRT_Facility`, `LRT_Tissue`,
   `LRT_Fraction`; `f_SeqRun` recorded but not in the model; model `~ condition`.
3. ~~Genome and annotation release~~ - answered 2026-12-12: use a modern reference, Ensembl *Mus musculus*
   **GRCm39, annotation release-105** (`Mus_musculus.GRCm39.105.gtf`), the newest release in the BABS nf-core
   reference tree (`/flask/reference/Genomics/babs_nfcore/genomes/mus_musculus/ensembl/GRCm39/`), with prebuilt `index/rsem_star/release-105`. The original analysis used GRCm38
   (Ensembl release-86 per the paper Methods; GEO data_processing says release-89); gene-level results are
   therefore compared to the publication by Ensembl gene id / symbol, not 1:1. A newer Ensembl release would need
   its own FASTA/GTF download and index build as a Slurm job (ask first).
4. **ASK - Significance thresholds** (padj cut-off, fold-change filter for tables, |log2FC| for highlighting).
5. **ASK - bioLOGIC**: whether a viewer is wanted; database, lab categories table, viewer short name, bioLOGIC
   project id (`operational.projects`).
6. ~~Colours~~ - answered 2026-12-12 (choice delegated to the analysis, following
   `general-figure-and-sample-styles-skill`): 8 distinct hues - five Crick template `GROUP_BASE` hues plus ColorBrewer Dark2
   `#D95F02` / `#E7298A` / `#1B9E77`, because the same-hue variants of `group_palette(8)` give colliding sample
   shades (Lab deltaE 1.9) and a black base shades to pure black.
   Crick_ColPos `#3264B9`, Crick_ColNeg `#7DD2FF`, Crick_SiPos `#C669FF`, Crick_SiNeg `#E7298A`, Bern_ColPos `#D95F02`,
   Bern_ColNeg `#FAE618`, Bern_SiPos `#1B9E77`, Bern_SiNeg `#B9E66E`; dataseries Crick `#3264B9`, Bern `#D95F02`.
   Sample shades from `sample_colors()`. Legends of sample-coloured figures state the three added hues.
7. **ASK - Delivery folder** under the BABS outputs root (`bulkRNAseq-finish-copy-results-to-output-folder`);
   lab folder expected `pachnisv`, scientist `yuuki.obata` - verify before copying.
8. **ASK - Manuscript details** for the report front page (title, abstract; whether to quote the Obata et al. 2020
   abstract or a new text).

All answers live in `design/GSE140291.analysis.settings.json` (skill `bulkRNAseq-main-define-analysis-settings`),
with the analyst's answers kept beside it in `design/GSE140291.settings.answers.json`.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Base design sheet | `.txt` (TSV) | `sample.id`, `sampleID`, `f_*`, `LRT_*`, `comp_*` (+ provenance `GSM`, `lims.id`, `original.sample.name`) | `examples/GSE140291.base.data.example.txt` |
| Design file | `.yaml` | sections `project`, `documentation`, `data`, `design`, `analysis`, `reporting` | `examples/GSE140291.design.yaml` |
| Sample sheet | `.csv` | `sampleName`, `sampleID`, provenance, `f_*`, `LRT_*`, `comp_*` | `examples/GSE140291.samples.csv` |
| Counts matrix | `.txt` (TSV) | `gene_id`, `gene_name` + one column per `sample.id`, in design-table order | `data/rsem.count.txt` |
| TPM matrix | `.txt` (TSV) | same columns as the counts matrix | `data/dfTPM.txt` |
| DE table | `.tsv` | `gene_id`, `gene_name`, `baseMean`, `log2FC`, `lfcSE`, `pvalue`, `padj`, `contrast` | `workdir/<book>/dge/GSE140291.comp_1.dge.tsv` |

`examples/GSE140291.base.data.example.txt` was assembled on 2026-12-12 from the decoded in-house contrasts and the
ENA run table of PRJNA589102 (title -> SRR / GSM); it is an example of the layout, not the live design file. The
live base sheet comes from `bulkRNAseq-prep-create-design-file-from-GEO`.

The design yaml and the sample sheet are generated from the base sheet once, then maintained by hand:

```bash
python scripts/design_txt_to_yaml.py <base sheet> GSE140291 <repo>/design
```

It writes `GSE140291.design.yaml` and `GSE140291.samples.csv`; values it cannot know are written as `ASK`;
`f_SeqRun` is listed with `modelled: false`.

## Workflow

### Start of every conversation

1. Load this skill, then the skill modules listed under *Integration with Bio Orchestrator*, and follow them for
   the whole conversation.
2. **Always plan before running anything beyond a single look-up** (several steps, long compute, a new analysis
   module, anything writing project data). The plan names the inputs, the steps and methods, the parameters, the
   outputs and their locations, and the expected run time / HPC use.
3. **Always confirm the plan with the analyst before executing it.** If the plan changes materially while working,
   stop and confirm again.
4. Specific tasks come in separate conversations; loading this skill alone is not a reason to start work.

### Run order

`bulkRNAseq-prep-GEO-download` (FASTQ) -> `bulkRNAseq-prep-create-design-file-from-GEO` (base sheet + answers) ->
`bulkRNAseq-main-create-design-file` -> `bulkRNAseq-main-run-nf-core-rnaseq` -> `bulkRNAseq-main-locate-input-data`
-> `bulkRNAseq-main-define-analysis-settings` -> `bulkRNAseq-main-deseq2-analysis` -> enrichment, report book,
review, website, presentation -> `bulkRNAseq-finish-copy-results-to-output-folder`.

### Analysis sections

1. Each analysis is a numbered book folder under `scripts/bulkRNAseq-enteric-neuron/analysis/` and a matching
   `workdir/<book>/` (`general-setup-folder-structure-and-project-directory`, `general-reproducible-analysis-environment`).
2. Every section reads the design yaml; nothing hard-codes sample names, groups or contrasts.
3. Every section writes its outputs under `workdir/<book>/` and records the parameters it actually used in the
   report text.
4. Results that the analyst is expected to act on (gene lists, DE tables) are written as files and linked from the
   report with a numbered legend (`general-html-report-style`), not pasted into prose.

## Algorithm / Methodology

### Method choice

- **Reference**: for a step you are unsure about, follow the standard bulk RNA-seq route - count-level input,
  filtering of unexpressed genes, DESeq2 with the model from the design file, shrunken log2 fold changes for
  ranking, BH-adjusted p-values.
- **R first for DE** (DESeq2 is the reference implementation), python for plotting and tables where it is easier;
  whichever side runs, the result leaves as a TSV keyed by `gene_id`, so the other side can read it.
- **Never re-derive the model from sample names.** Factors, LRT models and contrasts come from the design file.
- **Report every contrast it was asked for**, including the ones with no significant genes; an empty result is a
  result and is reported as such, with the group sizes.
- **Re-analysis of public data**: where a result can be compared with the publication or the original processing
  (GRCm38 Ensembl release-86 per the paper Methods (GEO data_processing says release-89; sources disagree) / DESeq2 1.10.1), say what differs in the processing before comparing numbers.

### Numbers and reporting

- Tables carry the full statistics (`baseMean`, `log2FC`, `lfcSE`, `pvalue`, `padj`); the report quotes numbers
  from the saved table, never from memory.
- Every figure legend names the contrast, the test and the n per group.

## Example Queries

- "Plan the differential expression analysis for project GSE140291."
- "Which contrasts are defined in this project?"
- "Where do the DE tables go?"
- "What are the group sizes for comp_4?"
- "Create the design yaml for this project."

## Example Output

```text
Plan: inputs = data/rsem.count.txt; steps = filter -> DESeq2 model ~ condition -> contrasts comp_1..comp_11
      + LRT_Facility, LRT_Tissue, LRT_Fraction; parameters = padj < ASK; outputs = workdir/<book>/dge/GSE140291.*.tsv,
      report chapter; run time / HPC = single Slurm job, ~15 min.
Confirmed by analyst: yes/no
```

## Output Structure

Project folder layout (`general-setup-folder-structure-and-project-directory`):

```text
<project>/
  data/            metadata/ (GEO, ENA, base sheet), fastq/raw/, fastq/by_sample/, rsem.count.txt, dfTPM.txt
  scripts/bulkRNAseq-enteric-neuron/   this git repo (no large files): analysis/, design/, scripts_slurm/, claude_skills/
  workdir/         per-book working outputs (nf-core run, DE tables, intermediate objects)
  html_local/      rendered reports
  envs/            container / venv / renv records
```

## Dependencies

Required: python (`pandas`, `numpy`, `matplotlib`, `pyyaml`) and R with DESeq2 for the DE step. Helper:
`scripts/design_txt_to_yaml.py`. Templates: `templates/design.yaml.template`, `templates/samples.csv.template`,
`templates/analysis_section.qmd.template`. Examples: `examples/GSE140291.base.data.example.txt`,
`examples/GSE140291.design.yaml`, `examples/GSE140291.samples.csv`.

## Gotchas

You will want to run a "quick" download, DESeq2 fit or render in the sandbox because it looks small. Do not:
cluster first - write the job, submit it through `general-hpc-connection-skill`, poll it, read the outputs back.

You will want to start the analysis straight away. Do not. Write the plan and confirm it with the analyst first
(see Workflow).

You will want to infer groups from the sample names because they read like `Bern_ColPos_1`. Do not. Read the design
file / the design yaml; the names are a convenience, the file is the contract.

You will want to add `f_SeqRun` to the model because the Crick libraries come from two runs. Do not: it was decided
to record it, not model it (and it is nested in facility). Show it in QC and PCA attribution instead.

`sampleID` (SRR) and `sample.id` (GEO title) are easy to swap; swapping them renames every sample in every figure.
The GEO title and the earlier in-house `sample.id` are the same string - check one row by hand against the ENA run
table before trusting a generated table.

The SRR accessions happen to run in design order (`SRR10435390` = `Bern_ColNeg_1` ... `SRR10435421` =
`Crick_SiPos_4`), and the ENA file report lists them in a different order; still never join FASTQ to samples by
position - join on the run accession.

Legacy design tables have CRLF line endings and empty strings in the `comp_*` columns for samples not in that
contrast; strip whitespace and treat `""` as "not in this contrast".

The skill modules were ported from an earlier BABS project on 2026-12-12. If a reference to another project turns
up, treat it as a defect: fix it in this repo rather than following it. The *Ahr* WT vs mutant comparison belongs to
the next project, not to this one.

## Safety

### Checklist (every analysis section)

- [ ] Plan written and confirmed by the analyst before the work started.
- [ ] Skill modules loaded and followed.
- [ ] Factors, LRT models and contrasts taken from the design file, not from sample names.
- [ ] Sample naming (`sample.id`) and colours (colour sheet) used in every figure and table.
- [ ] Outputs under the fixed paths; parameters used recorded in the report.
- [ ] Numbers in the text read back from the saved tables.
- [ ] Cluster first: downloads, alignment, DE, rendering and other heavy compute ran as Slurm jobs (account `u_babs`,
      partition `ncpu`), never in the sandbox or on a NEMO login node, unless the analyst explicitly agreed.
- [ ] No reference to another project left in the repo (the two grep checks above).

Nothing in `<project>/data/` is deleted or overwritten in place; new versions are written under a new name and the
analyst is told. The earlier in-house project of these samples is read-only.

## Agent Boundary

The agent plans, asks the analyst for the open decisions listed above, and confirms the plan before executing. The
helper script (`design_txt_to_yaml.py`) converts the base design table; the analysis code lives in the book
folders, not in this skill.

## Integration with Bio Orchestrator

Trigger: load at the start of every conversation in project GSE140291, then load the sibling skill modules below.

### Skill modules to load and respect throughout every analysis

Load all of them at the start (`skill("<name>")`; repo copies under `scripts/bulkRNAseq-enteric-neuron/claude_skills/`),
listed in run order:

| module | repo path | governs |
|---|---|---|
| `bulkRNAseq-prep-GEO-download` | `claude_skills/bulkRNAseq-prep-GEO-download/` | **runs first**: FASTQ of the GEO series from ENA/SRA into `data/fastq/raw/`, MD5 verification, sample-named links in `data/fastq/by_sample/`, download manifest |
| `bulkRNAseq-prep-create-design-file-from-GEO` | `claude_skills/bulkRNAseq-prep-create-design-file-from-GEO/` | builds the base design sheet and the answers file from the GEO / ENA metadata (factors, `comp_*`, `LRT_*`, provenance ids) **before** `bulkRNAseq-main-create-design-file` |
| `bulkRNAseq-main-create-design-file` | `claude_skills/bulkRNAseq-main-create-design-file/` | the design table, the DESeq2 model table and the project metadata JSON in `design/`; sample order, sample groups and colours; the count-matrix start (copy, rename run ids to sample names, re-order, save as `data/rsem.count.txt` / `data/dfTPM.txt`) |
| `bulkRNAseq-main-run-nf-core-rnaseq` | `claude_skills/bulkRNAseq-main-run-nf-core-rnaseq/` | running nf-core/rnaseq on NEMO: reference check, samplesheet in biological sample names, params file, Slurm head job, BAM + TPM outputs |
| `bulkRNAseq-main-locate-input-data` | `claude_skills/bulkRNAseq-main-locate-input-data/` | where the primary data and the nf-core/rnaseq results are, which quantification level is used, and the reference / samplesheet / pipeline versions for the report |
| `bulkRNAseq-main-define-analysis-settings` | `claude_skills/bulkRNAseq-main-define-analysis-settings/` | the analysis settings record `design/GSE140291.analysis.settings.json`: strandedness and read length, DE engine and model, thresholds, top variable genes, genes of interest, viewer and figure labels, bioLOGIC database, methods details |
| `bulkRNAseq-main-deseq2-analysis` | `claude_skills/bulkRNAseq-main-deseq2-analysis/` | DESeq2 called directly: per-comparison Wald fits, likelihood-ratio tests, shrunken fold changes, variance stabilisation, PCA and per-gene PC regression, in the viewer column contract |
| `bulkRNAseq-main-pca-variance-attribution` | `claude_skills/bulkRNAseq-main-pca-variance-attribution/` | which design factor (incl. the unmodelled `f_SeqRun`) explains each principal component |
| `bulkRNAseq-main-category-enrichment` | `claude_skills/bulkRNAseq-main-category-enrichment/` | gene category enrichment against the viewer's category database: project GMT, hypergeometric tests, fGSEA, clickable category links |
| `bulkRNAseq-main-analysis-report-book` | `claude_skills/bulkRNAseq-main-analysis-report-book/` | the Quarto book and the mirrored Jupyter notebook: chapter set, numbered legends, container and kernel setup, Slurm renders and post-render checks |
| `bulkRNAseq-main-methods-summary` | `claude_skills/bulkRNAseq-main-methods-summary/` | the methods chapter, incl. software and reproducibility |
| `bulkRNAseq-main-result-reasoning` | `claude_skills/bulkRNAseq-main-result-reasoning/` | the closing review chapter, written last and only from numbers already in checked tables |
| `bulkRNAseq-main-build-biologic-website` | `claude_skills/bulkRNAseq-main-build-biologic-website/` | the bioLOGIC website (only if wanted - ASK): viewer tables, link checks, gene sets, settings, experiment rows, read-only account, web folder, undo log |
| `bulkRNAseq-coverageplot-preprocessing` | `claude_skills/bulkRNAseq-coverageplot-preprocessing/` | optional: per-gene coverage, exon-bin and junction counts from the BAMs (strand-aware, size-factor normalised) |
| `bulkRNAseq-coverageplot-plotting` | `claude_skills/bulkRNAseq-coverageplot-plotting/` | optional: coverage figures and the coverage book |
| `bulkRNAseq-coverageplot-knockout-efficiency` | `claude_skills/bulkRNAseq-coverageplot-knockout-efficiency/` | optional and not needed for this design: exon / junction / transgene-read knockout level per sample (generic) |
| `bulkRNAseq-powerpoint-presentation` | `claude_skills/bulkRNAseq-powerpoint-presentation/` | the result-summary deck from the rendered books only; `presentations/GSE140291.result.summary.pptx` |
| `bulkRNAseq-publish-powerpoint-presentation-on-biologic` | `claude_skills/bulkRNAseq-publish-powerpoint-presentation-on-biologic/` | slide export and publication of the deck on bioLOGIC |
| `bulkRNAseq-finish-copy-results-to-output-folder` | `claude_skills/bulkRNAseq-finish-copy-results-to-output-folder/` | final delivery of `html_local/` to the BABS outputs folder (path ASK), manifest, lab-side check |
| `general-html-report-style` | `claude_skills/general-html-report-style/` | HTML report design, numbered legends with downloads, dynamic tables, drop-downs, post-render check |
| `general-setup-folder-structure-and-project-directory` | `claude_skills/general-setup-folder-structure-and-project-directory/` | project folder, `envs/ workdir/ html_local/ data/ scripts/`, no large files in `scripts/` |
| `general-reproducible-analysis-environment` | `claude_skills/general-reproducible-analysis-environment/` | R 4.5 / python 3.10 container, Jupyter + rpy2 notebooks, renv per sub-analysis, venv, Quarto book, nbstripout |
| `general-hpc-connection-skill` | `claude_skills/general-hpc-connection-skill/` | Slurm jobs on the Crick HPC |
| `general-figure-and-sample-styles-skill` | `claude_skills/general-figure-and-sample-styles-skill/` | figure style, Crick palette, sample shades + colour sheet, heatmaps, volcano + MA |
| `general-nf-metro-dokumentation-skill` | `claude_skills/general-nf-metro-dokumentation-skill/` | process map (first report chapter, rendered last) |

Precedence: explicit instructions from the analyst > this skill > the modules. Where modules disagree, follow
`general-html-report-style` for reports and `general-figure-and-sample-styles-skill` for figures, and say so.

## Maintenance

Review when the design file, the contrast set, the output paths or the module list change, and whenever one of the
open decisions above is answered (write the answer into this file and the design yaml). Staleness signals: a listed
module is renamed or removed; the base sheet gains or loses a `comp_*` column; the counts source changes; a path
with the pre-2026-12-12 folder name appears.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

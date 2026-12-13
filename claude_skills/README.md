# Claude skill modules - project GSE140291

Skill modules used by Claude Science sessions in project GSE140291 (re-analysis of GEO GSE140291: bulk RNA-seq of
enteric neurons (EGFP+) and non-neuronal cells (EGFP-) of colon and small intestine from mice at two facilities,
Crick and Bern; 32 single-end libraries; Pachnis lab, Yuuki Obata). Each folder is a self-contained module with a
`SKILL.md` (the rules), a `README.md` (one-screen summary) and, where useful, `scripts/`, `templates/` and `examples/`.

Load **`GSE140291-project-conventions` first in every conversation**; it lists the rest and their precedence.
The table lists the modules in run order (the two `prep-` modules first).

| module | load when | governs |
|---|---|---|
| `GSE140291-project-conventions` | start of every conversation | house rules: plan first and confirm with the analyst, the design and contrasts (`comp_1`..`comp_11`, `LRT_Facility` / `LRT_Tissue` / `LRT_Fraction`), sample naming, fixed output paths, the module list, the open decisions |
| `bulkRNAseq-prep-GEO-download` | **first**, for a public GEO series: before anything reads FASTQ | FASTQ of the GEO series from ENA / SRA into `data/fastq/raw/` (one file per SRR run), MD5 verification against ENA, sample-named links in `data/fastq/by_sample/`, download manifest |
| `bulkRNAseq-prep-create-design-file-from-GEO` | **second**, after the download and before `bulkRNAseq-main-create-design-file` | builds the base design sheet and the answers file from the GEO / ENA metadata: `sample.id` = GEO title, `sampleID` = SRR run, provenance ids, `f_*` factors, `LRT_*` models and `comp_*` contrasts |
| `bulkRNAseq-main-create-design-file` | after the input data are located, and whenever comparisons, samples or colours change | collects lab, scientist, bioLOGIC project + id, title and description; builds `design/design.table.txt`, `design/model.table.txt` and `design/<id>.metadata.json`; keeps the sample order of the sheet; prepares the count matrix when the analysis starts from counts |
| `bulkRNAseq-main-run-nf-core-rnaseq` | when processed data are missing or the pipeline must be re-run | asks for species and reference, checks the reference is readable, builds the nf-core samplesheet in the biological sample names, writes the params file and submits the Slurm head job (BAMs via `save_align_intermeds`) |
| `bulkRNAseq-main-locate-input-data` | before any chapter that reads counts, FASTQ or QC files | asks where the primary sequencing data and the nf-core/rnaseq results are and which quantification level is used; records the reference annotation release, samplesheet, launch command and tool versions for the report |
| `bulkRNAseq-main-define-analysis-settings` | once the input data are located and the design file is built, before the first analysis chapter | the analysis settings: library properties read from the pipeline (strandedness, read length), DE engine, model and thresholds, top variable genes, genes of interest, timecourse, viewer and figure labels, bioLOGIC database, and the tissue, collection and manuscript details the methods section needs |
| `bulkRNAseq-main-deseq2-analysis` | after the design file and the analysis settings exist, before the first analysis chapter | differential expression with DESeq2 called directly: per-comparison Wald fits, likelihood-ratio tests, shrunken fold changes, variance stabilisation, PCA and per-gene PC regression, written in the column names the bioLOGIC viewer parses and asserted against that contract before anything is written |
| `bulkRNAseq-main-pca-variance-attribution` | when the PCA chapter is written and the design has more than one factor | regresses each principal component on the design factors twice - independent (every factor in one model, p from dropping it) and dependent-tolerant (each factor alone) - and produces the per-component significance table and the two tile plots; the contrast between the panels is what exposes confounding |
| `bulkRNAseq-main-category-enrichment` | once differential expression results exist | gene category enrichment against the viewer's own category database: the project GMT keyed by cat_id, hypergeometric tests on the significant gene lists, fGSEA on the ranked lists, and the link conventions that make every reported category clickable |
| `bulkRNAseq-programs-decoupler` | after the DE analysis, before any pathway / TF activity chapter; own book `analysis/04_pathway_tf_activity/` | shared decoupleR infrastructure: mouse PROGENy / CollecTRI / DoRothEA fetched once by a Slurm job and cached with provenance (no sandbox fallback), gene universe and minsize coverage, Wald-statistic and gene-centred VST inputs, ulm / mlm policy, BH within each column, signed inferred scores; module renv, Slurm runners, book + rpy2 notebook scaffold |
| `bulkRNAseq-main-analysis-report-book` | when the analysis tables exist and the deliverable has to be written or rebuilt | the Quarto book and the mirrored Jupyter notebook: chapter set, numbered legends with a download link and an interactive link, continuous figure and table counters, container and kernel setup, Slurm renders and the post-render checks that must pass |
| `bulkRNAseq-main-methods-summary` | when the methods chapter of a book is written | the methods chapter from the recorded settings and versions: one module per step, software and reproducibility (container, Docker Hub digest, definition file, GitHub repository) |
| `bulkRNAseq-main-result-reasoning` | last, after every other chapter is computed, rendered and checked | the closing review: the results read back against the stated goals, the checks that attack the headline result, the effectors the literature names, the published context, and what would settle each open question |
| `bulkRNAseq-main-analysis-contextualization` | after `bulkRNAseq-main-result-reasoning`, before the website; again when the analyst uploads flagged PDFs | an extra report chapter placing the checked results in the published literature up to the present, with directions to maximise the dataset and follow-up analyses and experiments; mandatory LITERATURE RULES (no statement from memory, verbatim quotes <= 2 sentences with page/section and DOI/PMID, abstract-only papers limited to their abstract and flagged), quote verification script, flagged DOI list + retrieval table + cited list, Slurm runner |
| `bulkRNAseq-main-build-biologic-website` | after the report is rendered and `check_report.py` PASSED | the bioLOGIC website: tables in the viewer contract (incl. RSEM counts for the R download), the formatted Excel result table of all genes (`<id>.result.table.xlsx`, built before the render, Report section), link checks, gene sets, settings JSON, operational rows, users and permissions, read-only R account, web folder with tabs and a GitHub tab, undo log |
| `bulkRNAseq-coverageplot-preprocessing` | when coverage plots, exon-level or junction-level counts are needed (analysis module `NN_coverage_plots`) | strand-specific, size-factor-normalised fragment coverage per base from the BAMs, exon-bin and splice-junction counts, recovered DESeq2 size factors; the module renv linked from the shared renv cache; Slurm runners |
| `bulkRNAseq-coverageplot-plotting` | after the coverage preprocessing, for figures and the coverage book | IGV-style group tracks with exact replicate-agreement shading, transcript track with reference transcript and exon numbers, locus and intron-compressed exon views, per-sample tracks, highlight bands, per-exon tables; the coverage Quarto book |
| `bulkRNAseq-coverageplot-knockout-efficiency` | optional: only for a conditional allele that removes defined exons | knockout fraction per sample from deleted/retained exon coverage and junctions, reporter (e.g. eGFP) reads among unmapped reads, matched controls, negative-control gene, caveats; an optional chapter set of the coverage book switched on by a `knockout:` block |
| `bulkRNAseq-powerpoint-presentation` | when a result-summary presentation is wanted, after the books are rendered and checked | editable deck in the Crick template from existing results only: Minto ghost deck first, metadata cover, nf-metro schematic, downsized figures, number checks, editability audit |
| `bulkRNAseq-publish-powerpoint-presentation-on-biologic` | after the deck is approved and the website is live | JPEG per slide (`001_slide_1.jpg ...`) via a Slurm job, `slides/` + `report_presentations/` next to `html/` on the web folder (Slideshow), Report text section with the downloads |
| `bulkRNAseq-finish-copy-results-to-output-folder` | last: final delivery to the lab | `html_local/` -> lab outputs folder as `analysis_report/` (variant-spelling check, inherited ACLs kept, 755/644 on the copy), lab-side path verified, Report text section with that path |
| `bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps` | **project-specific - for this analysis only**: when the heatmaps chapter (`07_heatmaps.qmd`) is written or re-rendered | the *Neuron and glia heatmaps* subsection: every heatmap of the heatmaps chapter (top variable genes, genes of interest, each per-comparison gene set) also as two separate heatmaps, neurons (EGFP+, 16 samples) and glia / non-neuronal (EGFP-, 16 samples), each with own row z-scores and clustering; Quarto include `07b_heatmaps_neuron_glia.qmd` owned by the module |
| `general-setup-folder-structure-and-project-directory` | project set-up, deciding where a file belongs | project folder layout (`envs/ workdir/ html_local/ data/ scripts/`), no large files in `scripts/` |
| `general-reproducible-analysis-environment` | before running code | container, venv, renv, Jupyter + rpy2 notebooks, Quarto book, `envs/` record |
| `general-hpc-connection-skill` | anything that runs a tool over data | Slurm jobs on the Crick HPC |
| `general-figure-and-sample-styles-skill` | every figure | Crick palette, colour sheet, heatmaps, volcano and MA plots |
| `general-html-report-style` | every report | Quarto books, numbered legends with downloads, dynamic tables, post-render check |
| `general-nf-metro-dokumentation-skill` | process map chapter | metro-style process map (first chapter, rendered last) |

## Conventions for these modules

- **Cluster first**: all compute (downloads, alignment, DE, rendering, website builds, slide export) runs as Slurm
  jobs on Crick NEMO (account `u_babs`, partition `ncpu`, `general-hpc-connection-skill`); each compute-bearing module
  names its runner at the top of its `SKILL.md`. The sandbox only edits, looks up metadata and submits / polls jobs.
- The canonical copy of every module is the one in this repo; edit here, commit, republish.
- The repo is self-contained: no module may require a look-up in another project. The modules were ported on
  2026-12-12 from an earlier BABS bulk RNA-seq project and neutralised (project name, paths, GitHub repo, example
  group names, the `gse140291.*` style files; project-only examples removed or replaced by generic ones). A
  reference to any other project is a defect to fix, not a path to follow - neutralise it (placeholder, or the
  thing it illustrates) rather than re-pointing it at GSE140291, so the `general-` modules stay as general as
  possible. Pointers to shared templates are not allowed either: every module ships its own copy. Check before
  every commit with
  `grep -rniE 'rn26289|prlr|aliaga|amarsi|risha|mesentery|lactat|rn25207|amelie|snipf|gse286182|gse136831|gse128033|yunemvam|brintha|Ahr_WT_vs_MT|693_VPL' claude_skills/`
  (only the lines quoting the pattern should hit) and `grep -rnoE '/(nemo|camp|flask)/[A-Za-z0-9_./-]+' claude_skills/ | sort -u`
  (every absolute path inside this project or institute infrastructure).
- The project folder was renamed on 2026-12-12; only the new name
  (`693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis`) may appear in a module.
- Project-specific facts belong in `GSE140291-project-conventions` or in the project design files, not in a
  `general-` module.

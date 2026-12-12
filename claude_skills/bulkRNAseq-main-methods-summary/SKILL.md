---
name: bulkRNAseq-main-methods-summary
description: "Writes the bioinformatics methods section of a bulk RNA-seq project as publication-ready prose, split into independent modules (sequencing, alignment, QC, design, filtering, differential expression, LRT, unsupervised analysis, enrichment, software, data availability) that can be deleted individually without breaking the remaining text. Every version and parameter is read from the analysis records at render time, so the text cannot drift from the results. Load when a report is being assembled or a manuscript needs a methods section."
---

# Bulk RNA-seq methods summary

## Trigger

Fire when an analysis report is being written, or when an analyst asks for text to put in a paper. The
methods section is the one part of a report that leaves the institute, so it is worth generating rather
than retyping.

## Why This Exists

Methods sections are usually written from memory months after the analysis, which is where wrong versions
and half-remembered thresholds enter the literature. Generating the text from the same records the report
is built from removes that failure mode: the version of DESeq2 in the sentence is the version that ran.

The second problem is reuse. A methods section written as one block has to be rewritten whenever a paper
uses a subset of the analysis. Writing it as independent modules means the analyst deletes what they did
not use and the rest still reads correctly.

## The modules

One module per part of the analysis, each self-contained, each carrying a note on when it may be dropped:

| # | module | drop when |
|---|---|---|
| 1 | Sequencing | the paper describes sequencing in a shared methods section |
| 2 | Read processing, alignment and quantification | never, if counts are reported |
| 3 | Library quality control | the paper does not report QC |
| 4 | Experimental design | the paper describes the animals or samples itself |
| 5 | Filtering and normalisation | never, if differential expression is reported |
| 6 | Differential expression | never, if gene lists are reported |
| 7 | Likelihood-ratio tests | only pairwise comparisons are reported |
| 8 | Unsupervised analysis | no PCA, clustering or heatmap in the paper |
| 9 | Gene category enrichment | no enrichment result in the paper |
| 10 | Software and reproducibility | keep - journals increasingly require it (see below) |
| 11 | Data availability | edit to name the repository actually used |

**Module 10 must name the computing environment and the code.** It states, read from the `reproducibility`
block of the settings record (skill `bulkRNAseq-main-define-analysis-settings`), never typed:

- that every step and the report render ran inside an **Apptainer (Singularity) container**, by image name
  (without the Crick `.vN` suffix);
- the **Docker Hub** repository and tag (`boeings/r450.python310.ubuntu.22.04:2026.11`) and the image
  **digest** (`sha256:...`), so a reader can pull the exact build;
- the **definition file** URL (GitHub, `decusInLabore/singularityInstance`);
- that R packages were fixed with **renv**;
- the project **GitHub repository** URL (`git remote origin`, e.g. `https://github.com/decusInLabore/bulkRNAseq-enteric-neuron` for GSE140291).

Below the modules (not in the downloadable methods text) the chapter adds a callout **"How to obtain the
analysis container and code"** with copy-paste commands: (1) Crick - `ml Singularity/3.6.4` +
`singularity exec --bind /nemo,/camp <crick .sif> R`; (2) Docker Hub - `apptainer pull ... docker://<repo>@<digest>`,
by tag, and `docker pull`, with the note that the tag label `uk.ac.crick.babs.sif.sha256` equals the Crick
`.sif` sha256 (an `apptainer pull` rebuilds the `.sif`, so compare digests, not file checksums); (3) build
from the raw definition file with `apptainer build`; then `git clone` of the project repository and
`renv::restore()` in the book folder. Two render-time checks print into the chapter: the image the render
actually ran in (`$APPTAINER_CONTAINER` / `$SINGULARITY_CONTAINER`) against the recorded one, and whether the
repository URL is publicly visible (`curlGetHeaders`); a private repository adds a "make it public before
submission" note and the item is listed among the points to check before submission.

Rule 2 below (no internal paths) applies to the module prose; the Crick image path belongs only in the
callout, which is not part of the methods text.

**No module may depend on another.** That is the whole point: a module that begins "as described above"
breaks the moment the preceding one is deleted. Each module repeats the little context it needs.

## Hard rules for the text

1. **Every number and version comes from a record, not from the agent.** Read them from the analysis
   settings, the DE parameters file, the enrichment parameters file and `sessionInfo()` at render time.
   A hardcoded version string in a methods template is a defect.
2. **No internal paths, hostnames, cluster names or project directories.** The pipeline methods file
   written at alignment time contains them; that file is for the report, not for the manuscript. Write
   the publication prose separately.
3. **State what was done, not what was found.** No result, no interpretation, no gene names.
4. **Name what the analysis cannot know.** Animal work, dissection and RNA extraction are wet-lab methods
   and are not in any record the analysis holds - say so rather than inventing them.
5. **Describe the significance rule exactly as it was applied.** If no fold-change threshold entered the
   call, the text says so; this is the sentence reviewers check against the figures.
6. Past tense, passive, no citations inline - journals differ on citation style, so leave the tool names
   and versions and let the author add references.

## Output

Two forms, from one definition:

- the chapter itself, each module under its own heading with its "when to omit" note, so the analyst reads
  and copies from the report;
- `report_tables/<project_id>.methods.md`, the same modules in one markdown file, regenerated on every
  render and linked from the chapter.

## Where it goes in the report

As its own chapter near the end, **before** any results-review or discussion chapter. `templates/13_methods.qmd`
is the working version; it needs `_common.R` and `report_helpers.R` beside it and the analysis records in
the workdir.

## Gotchas

- Inserting a chapter into an existing book means renaming the chapters after it. The chapter file name
  appears in `_quarto.yml` twice - the render list and the sidebar contents - and in the `rn_init(chapter = )`
  call inside the file itself. Miss the last one and the figure numbering silently restarts.
- Delete the stale html of a renamed chapter from the output directory, or the post-render check counts
  its figures twice.
- If the settings record has no `reproducibility` block (older projects), re-run
  `create_analysis_settings.py` - it adds the block from the container and the git remote without asking.
  `docker_matches_crick_image` must be `true` before the Docker tag is cited; otherwise ask the analyst.
- Code blocks written from inside an R chunk (the container box) use `~~~bash` fences: a line starting with
  three backticks ends the knitr chunk early (`unexpected INCOMPLETE_STRING`).
- `sessionInfo()` prints package versions as `pkg_1.2.3`; parse with a regex rather than assuming a column.

## Safety

Read-only. It writes one chapter and one markdown file and touches no analysis output.

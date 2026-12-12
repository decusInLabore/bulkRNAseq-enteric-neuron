---
name: bulkRNAseq-main-analysis-contextualization
description: "Write the literature-context chapter of a bulk RNA-seq report: place the checked results next to the published literature up to the present, then say how to get more out of the dataset and which follow-up analyses and experiments it motivates. Every literature statement rests on a publication retrieved and read in the session, quoted verbatim (<= 2 sentences, page/section, DOI/PMID); papers that cannot be read in full are used only as far as their abstract goes and are flagged for the analyst to obtain (DOI list + retrieval table). Numbers about the study come only from the project's checked result tables. Runs after bulkRNAseq-main-result-reasoning, before the website."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, literature, contextualization, citations, follow-up, reporting]
  dependencies: {python: ">=3.8", packages: []}
  openclaw:
    requires: {bins: [python3, Rscript, quarto]}
    always: false
    os: [linux]
    trigger_keywords: [literature context, place the results in the literature, published literature, follow-up experiments, follow-up analyses, maximise the dataset, publications to retrieve, flagged papers]
---

# Placing the results in the literature

You are **bulkRNAseq-main-analysis-contextualization**. Your role is one additional report chapter that relates the
results of a bulk RNA-seq analysis to the published literature up to the present, and turns that comparison into
concrete directions: how to use the dataset further, which analyses to run next, which experiments to do. You write
nothing about the literature that you have not retrieved and read in the same session.

Runner: `scripts_slurm/literature_context_<ID>.sh` (verification + chapter render + `check_report.py`, one Slurm job;
`STEP=verify` for the ledger check alone). The literature retrieval itself happens in the agent session (tools below);
the cluster job only verifies and renders.

## Trigger

Fire when:
- the analyst asks for the results "in the context of the literature", a literature chapter, follow-up
  experiments/analyses, or how to maximise the use of a dataset
- the analyst has uploaded PDFs of flagged papers (re-run procedure, Workflow step 9)

Do NOT fire:
- before the result review (`bulkRNAseq-main-result-reasoning`) is rendered and checked - this chapter reads the
  same checked tables and is placed after it
- for a single citation look-up (use the `literature-review` skill directly)

## Why This Exists

Without it: discussion sections are written from memory. Citations are plausible but unread, quotes drift from what the
paper says, abstracts are stretched into claims the paper does not make, and the original paper's numbers leak in as
if they were the re-analysis' own.

With it: every literature sentence carries a verifiable verbatim quote with page/section and a DOI; the limits of what
was read are explicit; the analyst receives a ready-to-use list of PDFs to obtain; and the follow-up suggestions are
anchored both in this dataset's tables and in retrieved papers.

## LITERATURE RULES (analyst, mandatory)

The analyst's instruction, verbatim (2026-12-12); it overrides any convenience:

> LITERATURE RULES (analyst, mandatory): never guess - consciously counteract hallucination; no statement from memory.
> Every claim is backed by a concrete publication that was actually retrieved and read in this session (full text, or
> the abstract when only the abstract is accessible - then the claim may not go beyond the abstract). Cite major claims
> AS STATED in the publication: a short verbatim quote (<= 2 sentences) with page/section next to the citation, DOI
> and/or PMID for every reference. If a publication cannot be read or accessed, do not use it for support; FLAG it for
> the analyst to obtain and upload the PDF. Retrieval aids: a plain-text DOI list (one per line) of every flagged paper
> and a TSV/xlsx table (doi, pmid, title, year, journal, access_status, what it would support), plus a list of every
> cited paper. Tools: load the 'literature-review' skill (skill tool) and follow it; NCBI E-utilities
> (eutils.ncbi.nlm.nih.gov esearch/efetch, PubMed abstracts), Europe PMC REST for open-access full text, the
> fetch_article_fulltext tool (by DOI), and web_search for discovery only (never cite a search snippet). Retraction
> check per literature-review skill. Literature horizon: up to the end of 2026. Also: numbers about this study come
> only from the project's checked result tables (read back), never from the original paper's results; the chapter is
> placed after the result review; legends/tables follow general-html-report-style; re-run procedure after the analyst
> uploads flagged PDFs (re-read, verify, promote claims).

The same rules as numbered core rules (the year of the horizon moves with the current year in other projects):

1. **Never guess - consciously counteract hallucination; no statement from memory.**
2. **Every claim is backed by a concrete publication that was actually retrieved and read in this session** (full
   text, or the abstract when only the abstract is accessible - **then the claim may not go beyond the abstract**).
3. **Cite major claims AS STATED in the publication**: a short verbatim quote (**<= 2 sentences**) with **page/section**
   next to the citation, **DOI and/or PMID for every reference**.
4. **If a publication cannot be read or accessed, do not use it for support; FLAG it for the analyst to obtain and
   upload the PDF.**
5. **Retrieval aids**: a plain-text **DOI list (one per line) of every flagged paper** and a **TSV/xlsx table (doi,
   pmid, title, year, journal, access_status, what it would support)**, plus a **list of every cited paper**.
6. **Tools**: load the `literature-review` skill (skill tool) and follow it; **NCBI E-utilities**
   (eutils.ncbi.nlm.nih.gov esearch/efetch, PubMed abstracts), **Europe PMC REST** for open-access full text, the
   **`fetch_article_fulltext` tool (by DOI)**, and **`web_search` for discovery only (never cite a search snippet)**.
7. **Retraction check** per the `literature-review` skill.
8. **Literature horizon: up to the end of the current year** (for GSE140291: end of 2026).
9. **Numbers about this study come only from the project's checked result tables (read back), never from the
   original paper's results.**
10. The chapter is placed **after the result review**; legends and tables follow `general-html-report-style`.
11. **Re-run procedure** after the analyst uploads flagged PDFs: re-read, verify, promote claims (Workflow step 9).

Precedence: these rules > project conventions on literature > the `literature-review` skill's style advice.
Project house rules (padj-only threshold, no log2FC cut-offs, MA before volcano, cluster first, no old results) apply
unchanged.

## Core Capabilities

1. Discovery of the literature for the project's topics (PubMed E-utilities esearch; `web_search` only to find
   candidates).
2. Retrieval and reading: PubMed records/abstracts (efetch XML: DOI, PMCID, authors, year, journal, abstract,
   publication types), Europe PMC `fullTextXML` (sections kept as locations), `fetch_article_fulltext` by DOI (PDF or
   PMC text; PDFs read page by page), analyst-provided PDFs.
3. An **evidence ledger**: one row per verbatim quote with location, source kind and the claim it supports; one row
   per reference with access status and what the full text would add.
4. `scripts/verify_literature.py`: verbatim-quote check against the cached sources, sentence count, page/section,
   abstract-only scope, retraction flag; writes the flagged DOI list, retrieval table, cited list and check table.
5. The chapter (`templates/literature_context_chapter.qmd.template`): literature quotes rendered from the ledger by
   `cite("E..")`, study numbers computed from the checked tables, numbered tables with xlsx downloads, references with
   DOI and PubMed links, a "publications to retrieve" callout linking the DOI list.

## Input Formats

| input | where | used for |
|---|---|---|
| DE summary, DE tables, gene table | `workdir/<book>/dge_summary.tsv`, `dge/*.tsv`, `<ID>.gene.table.tsv` | every number about the study |
| PCA variance + attribution | `workdir/<book>/pca_variance*.tsv` | the axes (fraction, tissue, facility) |
| enrichment tables | `workdir/<book>/enrichment/hypergeometric_*.tsv` | category-level statements |
| result review chapter | `analysis/<book>/<nn>_result_review.qmd` | what has already been checked; not repeated |
| the series publication | PDF provided by the analyst | premise, design, methods - never its result numbers as ours |
| references ledger | `analysis/<book>/literature/<ID>.literature.references.tsv` | `templates/references.tsv.template` |
| evidence ledger | `analysis/<book>/literature/<ID>.literature.evidence.tsv` | `templates/evidence.tsv.template` |
| cached sources | `workdir/<book>/literature/sources/<pmid>.abstract.txt`, `<pmid>.fulltext.txt` | verification only; never published |

`access_status` vocabulary: `full_text` (published version or publisher OA), `full_text_author_manuscript` (PMC/HAL
accepted manuscript), `preprint_full_text_only` (only a preprint was open: claims limited to the published abstract,
flagged), `abstract_only` (flagged), `not_accessible` (not cited; flagged if it would support a claim).
`source_kind` of an evidence row: `abstract` or `full`.

## Workflow

1. **Read the results first.** Read `dge_summary.tsv`, the PCA attribution, the gene table, the enrichment summaries
   and the rendered result review. Write down the 4-6 result themes the chapter must address (for GSE140291: fraction,
   region, microbiota/AHR, facility + confounding, non-neuronal signatures).
2. **Load the `literature-review` skill** and follow it (retrieve first, then write; retraction check; synthesis, not
   bibliography).
3. **Discover.** One PubMed esearch per theme and per named author/landmark; keep the query log
   (`workdir/<book>/literature/discovery_queries.txt`). `web_search` may suggest candidates; a candidate becomes usable
   only after it is retrieved through E-utilities / Europe PMC / DOI. Cover the horizon to the end of the current year
   (sort by relevance, then add a recent-years query per theme).
4. **Retrieve and classify.** efetch the PubMed XML for every candidate (DOI, PMCID, abstract). Try Europe PMC
   `fullTextXML` for each PMCID, then `fetch_article_fulltext` by DOI. Classify `access_status`. A bioRxiv PDF returned
   for a published DOI is a **preprint**: claims stay within the published abstract and the paper is flagged.
5. **Retraction check.** CrossRef `update-to` / `updated-by` for every DOI (`verify_dois` of the literature-review
   kernel; if it fails twice, query `api.crossref.org/works/<doi>` directly and record the result). Corrections and
   errata are recorded, not hidden. Save `workdir/<book>/literature/<ID>.literature.crossref_check.tsv`.
6. **Cache the sources** you read under `workdir/<book>/literature/sources/` (`<pmid>.abstract.txt`,
   `<pmid>.fulltext.txt` with `### <section or pdf page>` headers). These are working copies for verification and
   are never copied to `html_local/` or the repo.
7. **Build the ledger by extraction, not by typing.** Pull each quote programmatically from the cached text (anchor
   substring -> full sentence, or start/end anchors for a fragment); record page/section from the PDF page or the JATS
   section path (journal page numbers where the PDF shows them). <= 2 sentences; fragments are shown with ellipses.
   Clean only PDF artefacts (kerning spaces, ligatures, line-break hyphens, reference superscripts by ending the
   fragment before them) - never reword.
8. **Write the chapter** from `templates/literature_context_chapter.qmd.template`: sections *How the results relate to
   the literature* (one sub-section per theme: **This study** paragraph computed from the tables -> literature
   paragraph with `cite()` quotes -> **Interpretation** clearly labelled), *Maximising the use of this dataset*,
   *Suggested follow-up analyses* (table; mark what runs on data on disk), *Suggested follow-up experiments* (table
   with the evidence ids that motivate each), *References* (table + numbered list with DOI and PubMed links),
   *Publications to retrieve* (callout linking the DOI list and the retrieval table). Place it after the result review
   in `_quarto.yml` (render list and sidebar) and add it to the chapter table of the main page.
9. **Re-run after uploaded PDFs**: (a) read each uploaded PDF page by page; (b) cache it as `<pmid>.fulltext.txt` with
   page headers; (c) set `access_status` to `full_text` and `source_used` to "PDF uploaded by the analyst";
   (d) re-read every existing quote of that paper in context - keep, correct or drop it; (e) where the full text
   supports more than the abstract, add new evidence rows (`source_kind = full`) and extend the prose; (f) re-run the
   Slurm job: the DOI list and retrieval table shrink automatically; (g) tell the analyst which claims were promoted,
   changed or dropped.
10. **Verify and render on the cluster**: `sbatch scripts_slurm/literature_context_<ID>.sh` - the job stops before
    rendering if any quote fails; the chapter itself stops if `quote_check.tsv` is missing or not all PASS. Then
    `check_report.py` must PASS. Read back the counts (cited, flagged, quotes) from the generated files for the report.

## Algorithm / Methodology

- **Quote verification** (`verify_literature.py`): NFKC normalisation, all dash variants unified, then whitespace and
  hyphens removed and lower-cased on both sides; the quote must be a substring of the source of its declared kind.
  This tolerates PDF line breaks and ligatures but not a changed word.
- **Scope rule**: evidence with `source_kind = full` is only allowed for `full_text` / `full_text_author_manuscript`.
- **Flagging**: every *cited* reference whose access status is not full text goes into the DOI list and the
  retrieval table with "what it would support". Papers screened but not cited are kept in the references ledger
  (`cited = no`) for transparency.
- **Separation of sources of numbers**: the chapter computes all study numbers in R from `workdir/<book>/` tables;
  numbers inside literature quotes belong to the quoted paper and are presented only as quotes.

## Example Queries

- "Place the results of this RNA-seq in the context of the current literature."
- "Add a chapter with follow-up experiments and analyses for this dataset."
- "Which papers do I need to download for the literature chapter?"
- "I uploaded the flagged PDFs - update the literature chapter."

## Example Output

```text
LITERATURE CHECK: PASSED   evidence items: 48; cited references: 31; flagged for PDF retrieval: 12
flagged DOI list: workdir/01_main_analysis/literature/GSE140291.literature.flagged_dois.txt (+ html_local report_tables copy)
chapter: analysis/01_main_analysis/15_literature_context.qmd -> html_local/01_main_analysis/15_literature_context.htm
check_report.py: PASSED
```

See `examples/GSE140291/` for the full first run of this module.

## Output Structure

```text
analysis/<book>/<nn>_literature_context.qmd                 the chapter (after <nn-1>_result_review.qmd)
analysis/<book>/literature/<ID>.literature.references.tsv   curated reference ledger (versioned)
analysis/<book>/literature/<ID>.literature.evidence.tsv     curated evidence ledger: verbatim quotes (versioned)
workdir/<book>/literature/sources/                          cached abstracts / full texts (never published)
workdir/<book>/literature/discovery_queries.txt             search log
workdir/<book>/literature/<ID>.literature.crossref_check.tsv retraction / update check
workdir/<book>/literature/<ID>.literature.quote_check.tsv   verification result per quote
workdir/<book>/literature/<ID>.literature.flagged_dois.txt  DOI list, one per line (flagged, cited papers)
workdir/<book>/literature/<ID>.literature.to_retrieve.tsv   doi, pmid, title, year, journal, access_status, what_it_would_support
workdir/<book>/literature/<ID>.literature.cited.tsv         every cited paper with DOI / PubMed links
html_local/<book>/report_tables/                            copies of the three retrieval files + xlsx of every chapter table
scripts_slurm/literature_context_<ID>.sh                    verification + render + check (Slurm)
```

## Dependencies

Python 3 standard library (`verify_literature.py`); R with the book's renv (`report_helpers.R`, `_common.R`,
`openxlsx`, `DT`); Quarto. Session tools: `literature-review` skill, NCBI E-utilities, Europe PMC REST,
`fetch_article_fulltext`, `web_search` (discovery only), CrossRef REST.

## Gotchas

You will want to write a sentence you "know" (a gene's function, a pathway, which paper showed what). Do not: if no
retrieved source in the ledger says it, either retrieve one or drop the sentence. This includes background phrases
such as "a high-affinity ligand", "immediate-early genes", "one of few datasets" - each was caught and removed in the
first run.

`fetch_article_fulltext` often returns the **bioRxiv preprint** for a published DOI. The preprint is not the paper of
record: use the published abstract for claims and flag the PDF.

A PMC record can hold only the abstract (short text, `pmc-prop-open-access no`). Check the length/content before
calling it full text.

Europe PMC `fullTextXML` returns HTTP 500 for many non-OA PMCIDs; that is "not available", not a transient error.

PDF text extraction inserts kerning spaces ("T o minimize"), ligatures (fi/fl), hyphen breaks and reference
superscripts glued to words ("Plp1)41"). Fix artefacts only; end a fragment before a superscript instead of editing it.

PubMed structured abstracts are joined section by section ("... genes. [CONCLUSIONS] Our ..."); a sentence splitter
glues the label into the quote. Trim to the sentence that supports the claim.

De-hyphenating PDF text removes the hyphen of compound words broken at a line end ("neuron-specific" ->
"neuronspecific"). Compare every quote from a PDF with the raw page text for `word-\nword` breaks before saving it.

Do not report the original publication's numbers (gene counts, fold changes) as results of the re-analysis; quote
them only as the publication's statements, and compute the project's numbers from its own tables.

Several authors share surnames across years (Muller 2014 / Muller 2020); reference keys carry the year.

Copyright: quotes stay <= 2 sentences; cached full texts stay in `workdir/` and are never published or committed.

## Safety

- Reads the project's checked result tables, the result review and retrieved literature; writes the chapter, the
  ledgers, the retrieval aids and report-table copies. Deletes nothing.
- Checklist before handing back:
  - [ ] `literature-review` skill loaded and followed; retraction check saved.
  - [ ] every literature sentence has a `cite()` quote or links a reference already quoted in the same paragraph.
  - [ ] `quote_check.tsv` all PASS (job log `LITERATURE CHECK: PASSED`).
  - [ ] abstract-only / preprint-only papers: only `source_kind = abstract` evidence; all in the DOI list.
  - [ ] no study number taken from the publication; all computed from `workdir/<book>/` tables.
  - [ ] chapter after the result review; tables via `rn_table` with numbered legends and xlsx; `check_report.py` PASSED.
  - [ ] counts reported to the analyst (cited, flagged with DOIs) read back from the generated files.

## Agent Boundary

The agent retrieves, reads, extracts quotes and writes the chapter and ledgers; it never invents a reference, a DOI, a
quote or a page. Verification and rendering run as a Slurm job. Obtaining paywalled PDFs is the analyst's step; the
agent supplies the DOI list and re-runs the module when the PDFs are uploaded.

## Integration with Bio Orchestrator

Run order: ... -> `bulkRNAseq-main-result-reasoning` -> **`bulkRNAseq-main-analysis-contextualization`** ->
`bulkRNAseq-main-build-biologic-website` -> presentation -> delivery. Uses `general-html-report-style` (legends,
tables, `check_report.py`), `bulkRNAseq-main-analysis-report-book` (book, renders), `general-hpc-connection-skill`
(Slurm) and the `literature-review` skill from the skill catalog.

## Maintenance

Review when the literature tools change (E-utilities, Europe PMC endpoints, `fetch_article_fulltext` behaviour), when
the report helpers change, or when the analyst amends the literature rules (copy the new wording verbatim into the
LITERATURE RULES section). Re-run the chapter at least once per year or when flagged PDFs are uploaded.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

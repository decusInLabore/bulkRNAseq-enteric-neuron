# Example: first run for GSE140291 (2026-12-12)

Project GSE140291 - nuclear RNA-seq of myenteric neurons (EGFP+ "Pos") and non-neuronal nuclei (EGFP- "Neg") from
colon and small intestine of SPF mice in two facilities (Crick, Bern); 32 libraries, n = 4 per group.
Chapter: `analysis/01_main_analysis/15_literature_context.qmd` (after `14_result_review.qmd`).

## Themes taken from the result review

1. neuronal vs non-neuronal nuclei (PC1, comp_1 / comp_2, markers of neurons, glia, macrophages, ICC)
2. colonic vs small-intestinal neuronal programmes (PC2, comp_3, LRT_Tissue, enrichment)
3. microbiota and AHR signalling in enteric neurons (Ahr, Prr5, Fam20c, Cyp1a1, Ahrr)
4. facility / vendor microbiota and reproducibility; the facility = sequencing-run confound (comp_4-7, LRT_Facility)
5. non-neuronal signatures (glia, muscularis macrophages, TLRs)

## Retrieval

- PubMed esearch: 49 queries (log: `workdir/01_main_analysis/literature/discovery_queries.txt`); 34 records fetched
  (efetch XML: DOI, PMCID, abstract).
- Europe PMC `fullTextXML`: 15 open-access full texts. `fetch_article_fulltext` by DOI for the rest: 4 PMC author
  manuscripts, 1 publisher OA PDF, 1 HAL accepted manuscript, 5 bioRxiv preprints (published versions not open ->
  claims limited to the published abstract, flagged), 7 abstract-only (flagged when cited).
- The series publication (Obata et al. 2020, Nature 578:284) read from the analyst's PDF (21 pages, page by page).
- CrossRef check of all 34 DOIs: all resolve; none retracted or withdrawn; correction / erratum / addendum records noted
  for Muller 2020, Muller 2014, Gaidatzis 2015 and Kabouridis 2015.
- `verify_dois` of the literature-review kernel returned "unverified (network)" twice; the CrossRef REST API was then
  queried directly (recorded in `GSE140291.literature.crossref_check.tsv`).

## Result

- 48 verbatim quotes from 31 cited publications; 3 publications screened but not cited (Zeisel 2018, Baghdadi 2022,
  Wright 2021).
- 12 cited publications flagged for PDF retrieval (`GSE140291.literature.flagged_dois.txt`).
- `verify_literature.py`: 48/48 PASS.

## Lessons (now in SKILL.md Gotchas)

- Drafted sentences that came from recall ("a high-affinity xenobiotic ligand", "immediate-early genes", "one of few
  datasets", "the most detailed taxonomy") were removed or replaced by quoted statements.
- A PubMed structured abstract joins sections ("... genes. [CONCLUSIONS] Our ...") - a sentence splitter can glue them
  into one quote; trim to the sentence that supports the claim.
- PDF de-hyphenation turned "neuron-specific" into "neuronspecific"; check line-break hyphens of compound words
  against the raw page text.

## Files

| file | content |
|---|---|
| `GSE140291.literature.references.tsv` | reference ledger (34 screened, 31 cited) |
| `GSE140291.literature.evidence.tsv` | evidence ledger (48 quotes) |
| `GSE140291.literature.flagged_dois.txt` | DOI list of the 12 flagged papers |
| `GSE140291.literature.to_retrieve.tsv` | retrieval table of the flagged papers |
| `GSE140291.literature.cited.tsv` | all cited papers with DOI / PubMed links |

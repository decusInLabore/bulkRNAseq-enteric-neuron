# bulkRNAseq-main-analysis-contextualization

An additional report chapter that places the checked bulk RNA-seq results in the context of the published literature
up to the present, then says how to get more out of the dataset and which follow-up analyses and experiments it
motivates. Rules: `SKILL.md` (the analyst's LITERATURE RULES are reproduced there verbatim and are mandatory).

Runs **after** `bulkRNAseq-main-result-reasoning` and **before** `bulkRNAseq-main-build-biologic-website`.

In one screen:
- no statement from memory - every literature claim comes from a paper retrieved and read in the session, shown as a
  verbatim quote (<= 2 sentences) with page/section and a DOI link; abstract-only papers are used only as far as the
  abstract goes;
- papers that could not be read in full are flagged: a DOI list (one per line) and a retrieval table for the analyst;
- numbers about the study are computed in the chapter from the project's checked tables, never taken from the paper;
- `scripts/verify_literature.py` checks every quote against the cached source before the chapter may render; the
  chapter stops if the check did not PASS;
- after the analyst uploads flagged PDFs: re-read, re-verify, promote claims, re-run (SKILL.md, Workflow step 9).

| file | purpose |
|---|---|
| `SKILL.md` | literature rules, workflow, verification method, gotchas, checklist |
| `scripts/verify_literature.py` | ledger verification + retrieval aids (stdlib Python) |
| `templates/literature_context_chapter.qmd.template` | chapter skeleton with `cite()` helper and the six sections |
| `templates/references.tsv.template` | reference ledger columns |
| `templates/evidence.tsv.template` | evidence (quote) ledger columns |
| `templates/flagged_dois.txt.template` | DOI list format |
| `templates/to_retrieve.tsv.template` | retrieval table columns |
| `templates/cited.tsv.template` | cited-paper list columns |
| `templates/literature_context.sh.template` | Slurm runner (verify -> render -> check_report) |
| `examples/GSE140291/` | the first run (2026-12-12): ledgers, retrieval aids, run notes |

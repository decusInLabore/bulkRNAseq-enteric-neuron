#!/usr/bin/env python3
"""verify_literature.py - check the literature ledger of a contextualization chapter and write the retrieval aids
(skill bulkRNAseq-main-analysis-contextualization). Standard library only.

Usage:
  python verify_literature.py --references <book>/literature/<ID>.literature.references.tsv \
                              --evidence   <book>/literature/<ID>.literature.evidence.tsv \
                              --sources    workdir/<book>/literature/sources \
                              --outdir     workdir/<book>/literature --prefix <ID>

Inputs
  references.tsv : ref_key, pmid, doi, authors, year, title, journal, access_status, source_used, cited,
                   flagged_for_pdf, would_support, crossref_resolves, retraction_check
  evidence.tsv   : evidence_id, ref_key, pmid, doi, quote, location, source_kind (abstract|full), claim_supported
  sources/       : <pmid>.abstract.txt (PubMed abstract) and, when the full text was read, <pmid>.fulltext.txt

Checks (exit 1 if any FAIL)
  1 every evidence row points to a reference with a DOI or PMID
  2 the quote is found verbatim (whitespace, hyphens, ligatures and case normalised) in the source it claims:
    source_kind=abstract -> <pmid>.abstract.txt ; source_kind=full -> <pmid>.fulltext.txt
  3 the quote is at most two sentences
  4 a reference that was NOT read in full (access_status abstract_only / preprint_full_text_only / not_accessible)
    may only carry source_kind=abstract evidence (the claim may not go beyond the abstract)
  5 every evidence row has a location (page / section)
  6 no cited reference is marked retracted / withdrawn in retraction_check

Outputs (in --outdir)
  <ID>.literature.flagged_dois.txt   one DOI per line: every CITED paper that could not be read in full (published version)
  <ID>.literature.to_retrieve.tsv    doi, pmid, title, year, journal, access_status, what_it_would_support
  <ID>.literature.cited.tsv          every cited paper with DOI / PubMed links, access level and evidence ids
  <ID>.literature.quote_check.tsv    one row per evidence item with the check results
"""
import argparse, csv, re, sys, unicodedata
from pathlib import Path

FULL = {"full_text", "full_text_author_manuscript"}


def norm(s):
    s = unicodedata.normalize("NFKC", s or "")
    for ch in "\u2010\u2011\u2012\u2013\u2014\u2212\u00ad":
        s = s.replace(ch, "-")
    return re.sub(r"[\s\-]+", "", s).lower()


def n_sentences(q):
    return len([x for x in re.split(r"(?<=[.!?])\s+(?=[A-Z])", q.strip()) if x])


def read_tsv(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(p, rows, cols):
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--references", required=True); ap.add_argument("--evidence", required=True)
    ap.add_argument("--sources", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()
    refs = read_tsv(a.references); ev = read_tsv(a.evidence); src = Path(a.sources); out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    by_pmid = {r["pmid"]: r for r in refs}
    fails, checks = [], []
    for e in ev:
        r = by_pmid.get(e["pmid"])
        row = dict(evidence_id=e["evidence_id"], ref_key=e["ref_key"], source_kind=e["source_kind"], location=e["location"])
        if r is None or not (r.get("doi") or r.get("pmid")):
            row["result"] = "FAIL: no reference with DOI/PMID"; fails.append(row); checks.append(row); continue
        f = src / f"{e['pmid']}.{'abstract' if e['source_kind'] == 'abstract' else 'fulltext'}.txt"
        text = f.read_text(encoding="utf-8") if f.exists() else ""
        found = bool(text) and norm(e["quote"]) in norm(text)
        ns = n_sentences(e["quote"])
        scope_ok = e["source_kind"] == "abstract" or r["access_status"] in FULL
        retracted = "retract" in (r.get("retraction_check") or "").lower().replace("no retraction", "")
        problems = []
        if not text: problems.append(f"source file missing ({f.name})")
        elif not found: problems.append("quote not found verbatim in source")
        if ns > 2: problems.append(f"quote has {ns} sentences (> 2)")
        if not scope_ok: problems.append(f"full-text evidence from a reference with access_status={r['access_status']}")
        if not e["location"].strip(): problems.append("no page/section")
        if retracted: problems.append("reference flagged as retracted")
        row.update(found=found, n_sentences=ns, scope_ok=scope_ok,
                   result="PASS" if not problems else "FAIL: " + "; ".join(problems))
        if problems: fails.append(row)
        checks.append(row)
    write_tsv(out / f"{a.prefix}.literature.quote_check.tsv", checks,
              ["evidence_id", "ref_key", "source_kind", "location", "found", "n_sentences", "scope_ok", "result"])

    cited_pmids = {e["pmid"] for e in ev}
    cited = []
    for r in refs:
        if r["pmid"] not in cited_pmids: continue
        ids = [e["evidence_id"] for e in ev if e["pmid"] == r["pmid"]]
        cited.append(dict(r, doi_url=f"https://doi.org/{r['doi']}" if r.get("doi") else "",
                          pubmed_url=f"https://pubmed.ncbi.nlm.nih.gov/{r['pmid']}/" if r.get("pmid") else "",
                          n_quotes=len(ids), evidence_ids=",".join(ids)))
    cited.sort(key=lambda r: (r["ref_key"].lower(), r["year"]))
    write_tsv(out / f"{a.prefix}.literature.cited.tsv", cited,
              ["ref_key", "authors", "year", "title", "journal", "doi", "doi_url", "pmid", "pubmed_url", "access_status",
               "source_used", "n_quotes", "evidence_ids", "retraction_check"])
    flagged = [r for r in cited if r["access_status"] not in FULL]
    (out / f"{a.prefix}.literature.flagged_dois.txt").write_text("".join(r["doi"] + "\n" for r in flagged if r.get("doi")),
                                                                 encoding="utf-8")
    write_tsv(out / f"{a.prefix}.literature.to_retrieve.tsv",
              [dict(r, what_it_would_support=r.get("would_support", "")) for r in flagged],
              ["doi", "pmid", "title", "year", "journal", "access_status", "what_it_would_support"])
    print(f"evidence items: {len(ev)}; PASS: {len(ev) - len(fails)}; FAIL: {len(fails)}")
    print(f"cited references: {len(cited)}; flagged for PDF retrieval: {len(flagged)}")
    for f_ in fails: print("FAIL", f_["evidence_id"], f_["ref_key"], f_["result"])
    print("LITERATURE CHECK:", "PASSED" if not fails else "FAILED")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()

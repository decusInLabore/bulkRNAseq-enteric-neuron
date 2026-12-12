#!/usr/bin/env python3
"""build_nfcore_samplesheet.py - write the nf-core/rnaseq samplesheet from the project design table
(skill bulkRNAseq-main-run-nf-core-rnaseq).

    python build_nfcore_samplesheet.py --design <repo>/design/design.table.txt \
        --fastq-dir <primary_data>/<run>/fastq --out <repo>/design/<project>.nfcore_samplesheet.csv \
        [--strandedness auto]

The `sample` column carries the BIOLOGICAL sample name (design column `sample.id`), not the LIMS id, so
every downstream nf-core output is already named the way the analysis names it. FASTQ files are found by
their LIMS id (design column `sampleID`) and paired by the _R1_/_R2_ token. Row order of the design table
is preserved - it is the display order of the samples.
"""
import argparse
import csv
import re
from pathlib import Path


def read_design(path):
    with open(path, newline="") as fh:
        return [{k.strip('"'): (v or "").strip().strip('"') for k, v in r.items()}
                for r in csv.DictReader(fh, delimiter="\t")]


def find_pairs(fastq_dir, lims_id):
    """-> (R1 list, R2 list) for one library, sorted by lane."""
    hits = sorted(Path(fastq_dir).glob("%s_*.fastq.gz" % lims_id))
    r1 = [p for p in hits if re.search(r"_R1[_.]", p.name)]
    r2 = [p for p in hits if re.search(r"_R2[_.]", p.name)]
    return r1, r2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--fastq-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--strandedness", default="auto",
                    help="auto (default, inferred by the pipeline) | forward | reverse | unstranded")
    ap.add_argument("--resolve-symlinks", action="store_true",
                    help="write the resolved target path instead of the symlink path")
    a = ap.parse_args()

    design = read_design(a.design)
    rows, problems = [], []
    for d in design:
        lims, name = d["sampleID"], d["sample.id"]
        r1, r2 = find_pairs(a.fastq_dir, lims)
        if not r1:
            problems.append("%s (%s): no R1 FASTQ found" % (name, lims))
            continue
        if len(r1) != len(r2):
            problems.append("%s (%s): %d R1 but %d R2 files" % (name, lims, len(r1), len(r2)))
            continue
        for f1, f2 in zip(r1, r2):          # one row per lane; nf-core merges same-sample rows
            p1, p2 = (f1.resolve(), f2.resolve()) if a.resolve_symlinks else (f1, f2)
            rows.append({"sample": name, "fastq_1": str(p1), "fastq_2": str(p2),
                         "strandedness": a.strandedness})
    if problems:
        raise SystemExit("samplesheet NOT written:\n  " + "\n  ".join(problems))

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample", "fastq_1", "fastq_2", "strandedness"])
        w.writeheader()
        w.writerows(rows)
    print("written %s (%d rows, %d samples, strandedness=%s)"
          % (out, len(rows), len({r["sample"] for r in rows}), a.strandedness))


if __name__ == "__main__":
    main()

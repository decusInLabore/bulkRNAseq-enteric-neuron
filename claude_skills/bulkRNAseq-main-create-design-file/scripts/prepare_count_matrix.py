#!/usr/bin/env python3
"""prepare_count_matrix.py - start an analysis from an existing count matrix (skill bulkRNAseq-main-create-design-file).

    python prepare_count_matrix.py --design <repo>/design/design.table.txt \
        --counts <source>/rsem.merged.gene_counts.tsv [--tpm <source>/rsem.merged.gene_tpm.tsv] \
        --datadir <project>/data

Steps, in this order:
  1. copy the source matrices into <project>/data/ unchanged (provenance copy, never edited),
  2. map each column to a biological sample name (design column `sample.id`). A column may carry the
     sequencing LIMS id (`sampleID`), the LIMS id followed by the submitter's name, or - when the pipeline
     was launched with a samplesheet written in the biological names - the `sample.id` itself; the rule used
     is printed so it can be checked,
  3. re-order the columns into the row order of the design table (= display order in the viewer),
  4. save the edited tables under the fixed project names:
        counts -> <project>/data/rsem.count.txt
        TPM    -> <project>/data/dfTPM.txt

The source matrix is never modified in place, and a sample that is in one table but not the other is an
error, not something to drop silently.
"""
import argparse
import csv
import shutil
from pathlib import Path


def read_matrix(path):
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    return rows[0], rows[1:]


def resolve_column(key, mapping, names):
    """count-matrix column header -> (biological sample name, which rule matched)."""
    if key in mapping:
        return mapping[key], "LIMS id"
    if key in names:
        return key, "already the biological sample name"
    hits = [v for k, v in mapping.items() if key.startswith(k + "_")]
    if len(hits) == 1:
        return hits[0], "<LIMS id>_<submitter name>"
    hits = [n for n in names if key.startswith(n + "_")]
    if len(hits) == 1:
        return hits[0], "<sample.id>_<suffix>"
    return None, ""


def rename_and_order(header, body, mapping, order, id_cols):
    """id_cols = leading annotation columns (gene_id, transcript_id, gene_name ...) kept as they are."""
    lead = header[:id_cols]
    cols, rules = {}, set()
    for i, h in enumerate(header[id_cols:], start=id_cols):
        key = h.strip().strip('"')
        name, rule = resolve_column(key, mapping, set(order))
        if name is None:
            raise SystemExit("column '%s' of the count matrix is not in the design table" % key)
        rules.add(rule)
        cols[name] = i
    print("   column mapping rule(s):", ", ".join(sorted(rules)))
    missing = [s for s in order if s not in cols]
    if missing:
        raise SystemExit("samples in the design table but not in the matrix: %s" % missing)
    extra = [s for s in cols if s not in order]
    if extra:
        raise SystemExit("samples in the matrix but not in the design table: %s" % extra)
    idx = [cols[s] for s in order]
    out_header = lead + list(order)
    out_body = [r[:id_cols] + [r[i] for i in idx] for r in body]
    return out_header, out_body


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--tpm", default="")
    ap.add_argument("--datadir", required=True)
    ap.add_argument("--id-cols", type=int, default=2, help="leading annotation columns in the matrix")
    ap.add_argument("--counts-out", default="rsem.count.txt")
    ap.add_argument("--tpm-out", default="dfTPM.txt")
    a = ap.parse_args()

    data = Path(a.datadir)
    data.mkdir(parents=True, exist_ok=True)

    with open(a.design, newline="") as fh:
        drows = [{k.strip('"'): v.strip('"') for k, v in r.items()}
                 for r in csv.DictReader(fh, delimiter="\t")]
    mapping = {r["sampleID"]: r["sample.id"] for r in drows}
    order = [r["sample.id"] for r in drows]          # design row order = display order

    for src, out_name in [(a.counts, a.counts_out), (a.tpm, a.tpm_out)]:
        if not src:
            print("no TPM table given - skipping (the viewer and the report need one; ask where it is)")
            continue
        src = Path(src)
        raw_copy = data / src.name
        if raw_copy.resolve() != src.resolve():
            shutil.copyfile(src, raw_copy)           # 1. provenance copy, unchanged
            print("copied", src, "->", raw_copy)
        header, body = read_matrix(raw_copy)
        header, body = rename_and_order(header, body, mapping, order, a.id_cols)   # 2. + 3.
        dest = data / out_name                                                     # 4.
        with open(dest, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(header)
            w.writerows(body)
        print("written", dest, "(%d rows x %d samples)" % (len(body), len(order)))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""create_design_files.py - build the bulk RNA-seq design table, the DESeq2 model table and the project
metadata JSON from a base design sheet plus the analyst's answers (skill bulkRNAseq-main-create-design-file).

    python create_design_files.py --base <base.data.txt> --meta <answers.json> --outdir <repo>/design

The base sheet carries one row per library, IN THE ORDER THE SAMPLES ARE TO BE DISPLAYED, with:
  sampleID               sequencing run / LIMS id (e.g. SRR10435390)
  sample.id              biological sample name used in the analysis (e.g. Bern_ColNeg_1)
  original.sample.name   name the submitter used (optional)
  f_<factor>             experimental factors
  LRT_<factor>           sample grouping for a likelihood-ratio test
  comp_<n>               DGE comparison membership, "1_<group>" (numerator) / "2_<group>" (reference),
                         empty when the sample is not part of that comparison

Row order is preserved everywhere: it sets the display order in the data viewer.
Nothing is invented - a value that is not in the base sheet or the answers file is written as ASK.
"""
import argparse
import csv
import json
import os
import re
from collections import Counter, OrderedDict
from pathlib import Path

ASK = "ASK"
DESIGN_COLUMNS_FIXED = ["sample.group", "dataseries", "sampleID", "original.sample.name", "sample.id"]
DESIGN_COLUMNS_TAIL = ["dataseries_color", "sample.group_color"]


def read_table(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        sniff = fh.readline()
        fh.seek(0)
        delim = "\t" if "\t" in sniff else ","
        return [OrderedDict((k, (v or "").strip().strip('"')) for k, v in row.items())
                for row in csv.DictReader(fh, delimiter=delim)]


def write_quoted_tsv(path, columns, rows):
    """Write the R-style quoted, tab-separated table the bulkRNAseq workflow expects."""
    def cell(v):
        return v if re.fullmatch(r"-?\d+(\.\d+)?|TRUE|FALSE", str(v)) else '"%s"' % v
    with open(path, "w", newline="") as fh:
        fh.write("\t".join('"%s"' % c for c in columns) + "\n")
        for r in rows:
            fh.write("\t".join(cell(r.get(c, "")) for c in columns) + "\n")


def comparison_name(values):
    """1_/2_ tags of one comp_ column -> '<name1>_vs_<name2>' (legacy Part_0 rule: sort, strip prefix)."""
    tags = sorted(v for v in set(values) if v)
    names = [re.sub(r"^[12]_", "", t) for t in tags]
    return "_vs_".join(names) if names else ""


def build_model_table(rows, overrides=None):
    """overrides: {comparisonID: {model, reducedModel, normalizeAllSamplesTogether, betaPrior, reason}}

    A comparison that needs a covariate (a batch, a nuisance factor) carries it in its own `model`
    string; `betaPrior` must then be FALSE, because the DESeq2 prior is not used with a multi-factor
    design and the fold change is shrunken with lfcShrink instead.
    """
    overrides = overrides or {}
    model = []
    for col in [c for c in rows[0] if c.startswith("comp_")]:
        name = comparison_name([r[col] for r in rows]) or col.replace("comp_", "")
        row = {"comparison": name, "comparisonID": col, "test": "Wald", "type": "DGE",
               "model": "~ condition", "reducedModel": "",
               "normalizeAllSamplesTogether": "FALSE", "betaPrior": "TRUE"}
        for k, v in overrides.get(col, {}).items():
            if k in row:
                row[k] = v
        if row["model"] != "~ condition" and str(row["betaPrior"]).upper() == "TRUE":
            raise SystemExit("%s: a multi-factor model needs betaPrior FALSE" % col)
        model.append(row)
    for col in [c for c in rows[0] if c.startswith("LRT_")]:
        model.append({"comparison": col, "comparisonID": col, "test": "LRT", "type": "LRT",
                      "model": "~ condition", "reducedModel": "~1",
                      "normalizeAllSamplesTogether": "FALSE", "betaPrior": ""})
    return model


def colours_from_reference(path, group_map):
    """Read sample.group -> sample.group_color (and dataseries_color) from another project's design table."""
    ref = read_table(path)
    pal = {}
    for r in ref:
        g = r.get("sample.group", "")
        if g and g not in pal:
            pal[g] = {"sample.group_color": r.get("sample.group_color", ""),
                      "dataseries_color": r.get("dataseries_color", "")}
    out = {}
    for own, ref_group in (group_map or {}).items():
        out[own] = pal.get(ref_group, {})
    return out, pal


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True, help="base design sheet (row order = display order)")
    ap.add_argument("--meta", required=True, help="answers JSON (lab, scientist, project, title, description, ...)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    rows = read_table(a.base)
    meta = json.loads(Path(a.meta).read_text())
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    for req in ["sampleID", "sample.id"]:
        if req not in rows[0]:
            raise SystemExit("base sheet must have a '%s' column; found %s" % (req, list(rows[0])))

    f_cols = [c for c in rows[0] if c.startswith("f_")]
    lrt_cols = [c for c in rows[0] if c.startswith("LRT_")]
    comp_cols = [c for c in rows[0] if c.startswith("comp_")]

    # sample.group / dataseries: from the answers file, else derived from sample.id (strip trailing _<n>)
    grp_rule = meta.get("design", {}).get("sample_group_from", "sample.id_strip_replicate")
    ds_rule = meta.get("design", {}).get("dataseries_from", f_cols[0] if f_cols else "")
    design = []
    for r in rows:
        d = OrderedDict()
        if grp_rule == "sample.id_strip_replicate":
            d["sample.group"] = re.sub(r"_[^_]*\d+$", "", r["sample.id"])
        else:
            d["sample.group"] = r.get(grp_rule, ASK)
        d["dataseries"] = r.get(ds_rule, ASK).replace(" ", "") if ds_rule else ASK
        d["sampleID"] = r["sampleID"]
        d["original.sample.name"] = r.get("original.sample.name", "")
        d["sample.id"] = r["sample.id"]
        for c in f_cols + lrt_cols + comp_cols:
            d[c] = r[c]
        design.append(d)

    # colours
    col_cfg = meta.get("colors", {})
    ref_pal = {}
    if col_cfg.get("reference_design_table"):
        mapped, ref_pal = colours_from_reference(col_cfg["reference_design_table"], col_cfg.get("group_map", {}))
        for d in design:
            m = mapped.get(d["sample.group"], {})
            d["sample.group_color"] = col_cfg.get("sample_group_color", {}).get(
                d["sample.group"], m.get("sample.group_color", ASK))
            d["dataseries_color"] = col_cfg.get("dataseries_color", {}).get(
                d["dataseries"], m.get("dataseries_color", ASK))
    else:
        for d in design:
            d["sample.group_color"] = col_cfg.get("sample_group_color", {}).get(d["sample.group"], ASK)
            d["dataseries_color"] = col_cfg.get("dataseries_color", {}).get(d["dataseries"], ASK)

    columns = DESIGN_COLUMNS_FIXED + f_cols + lrt_cols + comp_cols + DESIGN_COLUMNS_TAIL
    design_fn = out / "design.table.txt"
    write_quoted_tsv(design_fn, columns, design)

    model = build_model_table(rows, meta.get("model_overrides"))
    model_fn = out / "model.table.txt"
    write_quoted_tsv(model_fn, ["comparison", "comparisonID", "test", "type", "model",
                                "reducedModel", "normalizeAllSamplesTogether", "betaPrior"], model)

    # metadata JSON: the answers plus everything derived from the sheet
    groups = list(dict.fromkeys(d["sample.group"] for d in design))
    meta_out = OrderedDict(meta)
    # absolute but NOT symlink-resolved: project trees are often reached through a symlinked alias and the
    # record should keep the path the analyst and every other record use
    meta_out["design_files"] = {"base_sheet": os.path.abspath(a.base),
                                "design_table": os.path.abspath(design_fn),
                                "model_table": os.path.abspath(model_fn)}
    meta_out["samples"] = {
        "n": len(design),
        "order": [d["sample.id"] for d in design],
        "lims_to_sample_id": OrderedDict((d["sampleID"], d["sample.id"]) for d in design),
        "sample_groups": OrderedDict((g, sum(1 for d in design if d["sample.group"] == g)) for g in groups),
        "order_note": "row order of the base sheet = display order in the data viewer; never re-sort",
    }
    meta_out["factors"] = {c: dict(Counter(r[c] for r in rows)) for c in f_cols}
    meta_out["lrt_models"] = {c: dict(Counter(r[c] for r in rows if r[c])) for c in lrt_cols}
    meta_out["comparisons"] = []
    for c in comp_cols:
        tags = sorted({r[c] for r in rows if r[c]})
        num = next((t for t in tags if t.startswith("1_")), ASK)
        ref = next((t for t in tags if t.startswith("2_")), ASK)
        meta_out["comparisons"].append(OrderedDict([
            ("comparisonID", c),
            ("comparison", comparison_name([r[c] for r in rows])),
            ("numerator_tag", num), ("reference_tag", ref),
            ("n_numerator", sum(1 for r in rows if r[c] == num)),
            ("n_reference", sum(1 for r in rows if r[c] == ref)),
            ("samples_numerator", [r["sample.id"] for r in rows if r[c] == num]),
            ("samples_reference", [r["sample.id"] for r in rows if r[c] == ref]),
        ]))
    if ref_pal:
        meta_out.setdefault("colors", {})["reference_palette"] = ref_pal

    meta_fn = out / ("%s.metadata.json" % meta.get("project", {}).get("lims_id", "project"))
    meta_fn.write_text(json.dumps(meta_out, indent=2) + "\n")

    print("written", design_fn, "(%d samples, %d columns)" % (len(design), len(columns)))
    print("written", model_fn, "(%d DGE + %d LRT rows)" % (len(comp_cols), len(lrt_cols)))
    print("written", meta_fn)
    missing = [k for k, v in [("design.table ASK cells", sum(str(v).count(ASK) for d in design for v in d.values()))] if v]
    if missing:
        print("NOTE: design table still contains ASK cells - resolve with the analyst")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""create_design_from_geo.py - turn a public GEO series into the base sheet and answers file of
bulkRNAseq-main-create-design-file (skill bulkRNAseq-prep-create-design-file-from-GEO).

Three sub-commands, run in this order:

  inspect  --gse GSExxxx [--cache DIR]
           Series overview. A SuperSeries lists its SubSeries and stops: choose one (--subseries).
  propose  --curation <id>.geo_curation.json | --gse GSExxxx [...]
           Parse GEO + ENA (+ optional prior in-house design file), propose f_ factors, groups, LRTs and
           contrasts, write the REVIEW table and a draft curation file. Writes NOTHING final.
  emit     --curation <id>.geo_curation.json --confirmed
           Only after the analyst has read the review table: writes the base sheet, <id>.answers.json and the
           provenance record, then calls the main module's create_design_files.py (unmodified) for
           design.table.txt / model.table.txt / <id>.metadata.json, adds the pass-through columns
           (GSM, LIMS id ...), writes the sample colour sheet and the nf-core samplesheet stub.

Stdlib + pandas only. Nothing is invented: what GEO/ENA/the prior cannot tell is written as ASK.
"""
import argparse
import colorsys
import copy
import csv
import datetime
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
from collections import OrderedDict

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geo_ena_lib as gel  # noqa: E402

ASK = "ASK"
HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_MAIN = os.path.normpath(os.path.join(HERE, "..", "..", "bulkRNAseq-main-create-design-file",
                                             "scripts", "create_design_files.py"))
STRIP_REP = r"_[^_]*\d+$"   # the main module's rule 'sample.id_strip_replicate' (kept identical)

# hue families for automatic PROVISIONAL palettes: (dark, light) pairs per family, cycled per dataseries
HUE_FAMILIES = [
    ["#b2182b", "#f4a582", "#d95f0e", "#fdd0a2", "#7f0000", "#fc9272"],   # reds / oranges
    ["#2166ac", "#92c5de", "#542788", "#b2abd2", "#08306b", "#9ecae1"],   # blues / purples
    ["#1b7837", "#a6dba0", "#01665e", "#80cdc1", "#00441b", "#c7e9c0"],   # greens / teals
    ["#8c510a", "#dfc27d", "#525252", "#bdbdbd", "#543005", "#f6e8c3"],   # browns / greys
]


# ----------------------------------------------------------------------------------------------- utils
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def now():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def deep_merge(a, b):
    out = copy.deepcopy(a)
    for k, v in (b or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def read_prior(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        head = fh.readline()
        fh.seek(0)
        delim = "\t" if "\t" in head else ","
        rows = [OrderedDict((k.strip().strip('"'), (v or "").strip().strip('"')) for k, v in r.items())
                for r in csv.DictReader(fh, delimiter=delim)]
    return rows


def is_hex(v):
    return bool(re.fullmatch(r"#[0-9A-Fa-f]{6}", str(v or "")))


def shade(hex_colour, t):
    """t<0 darkens (mix with black), t>0 lightens (mix with white)."""
    r, g, b = (int(hex_colour[i:i + 2], 16) / 255 for i in (1, 3, 5))
    if t < 0:
        r, g, b = (c * (1 + t) for c in (r, g, b))
    else:
        r, g, b = (c + (1 - c) * t for c in (r, g, b))
    return "#%02X%02X%02X" % tuple(int(round(c * 255)) for c in (r, g, b))


def load_curation(args):
    cur = {}
    if getattr(args, "curation", None) and os.path.exists(args.curation):
        with open(args.curation) as fh:
            cur = json.load(fh, object_pairs_hook=OrderedDict)
    for k in ["gse", "subseries", "cache", "prior", "project_id"]:
        v = getattr(args, k, None)
        if v:
            if k == "prior":
                cur.setdefault("prior", {})["path"] = v
            else:
                cur[k] = v
    if not cur.get("gse"):
        raise SystemExit("no --gse given and none in the curation file")
    cur.setdefault("cache", os.path.join(os.getcwd(), "geo_cache"))
    return cur


# --------------------------------------------------------------------------------------------- inspect
def resolve_series(cur, quiet=False):
    """Return (target accession, parsed SOFT, list of source records). Stops on an undecided SuperSeries."""
    gse = cur["gse"]
    path, url = gel.fetch_family_soft(gse, cur["cache"])
    soft = gel.parse_family_soft(path)
    sources = [{"what": "GEO family SOFT", "accession": gse, "url": url, "local": path,
                "sha256": sha256(path), "retrieved": now()}]
    subs = gel.subseries_of(soft["series"])
    if subs:
        if not cur.get("subseries"):
            print("%s is a SuperSeries of %d SubSeries:" % (gse, len(subs)))
            for s in subs:
                p, _ = gel.fetch_family_soft(s, cur["cache"])
                ss = gel.parse_family_soft(p)
                print("  %s  n=%-3d %s" % (s, len(ss["samples"]), gel.first(ss["series"].get("title"))))
            raise SystemExit(2)  # ASK the analyst which SubSeries; re-run with --subseries
        if cur["subseries"] not in subs:
            raise SystemExit("%s is not a SubSeries of %s (%s)" % (cur["subseries"], gse, subs))
        target = cur["subseries"]
        path, url = gel.fetch_family_soft(target, cur["cache"])
        soft = gel.parse_family_soft(path)
        sources.append({"what": "GEO family SOFT (SubSeries)", "accession": target, "url": url,
                        "local": path, "sha256": sha256(path), "retrieved": now()})
    else:
        target = gse
    return target, soft, sources


def cmd_inspect(args):
    cur = load_curation(args)
    target, soft, _ = resolve_series(cur)
    s = soft["series"]
    print("series   :", target, "-", gel.first(s.get("title")))
    print("relation :", dict(gel.relation_ids(s)))
    print("platform :", ", ".join("%s %s" % (k, gel.first(v.get("title"))) for k, v in soft["platforms"].items()))
    print("samples  :", len(soft["samples"]))
    keys = list(OrderedDict.fromkeys(k for x in soft["samples"] for k in x["characteristics"]))
    for k in keys:
        vals = OrderedDict.fromkeys(x["characteristics"].get(k, "") for x in soft["samples"])
        print("  %-8s %-28s %s" % ("VARIES" if len(vals) > 1 else "const", k, " | ".join(vals)))
    print("processing:", dict(gel.processing_facts(soft["samples"])))


# ------------------------------------------------------------------------------------------ build table
def geo_table(soft):
    rows = []
    for x in soft["samples"]:
        r = OrderedDict()
        r["GSM"] = x["accession"]
        r["title"] = gel.first(x.get("title"))
        r["source_name"] = gel.first(x.get("source_name_ch1"))
        r["organism"] = gel.first(x.get("organism_ch1"))
        r["platform_id"] = gel.first(x.get("platform_id"))
        r["instrument_model"] = gel.first(x.get("instrument_model"))
        r["library_strategy"] = gel.first(x.get("library_strategy"))
        r["library_source"] = gel.first(x.get("library_source"))
        r["library_selection"] = gel.first(x.get("library_selection"))
        r["molecule"] = gel.first(x.get("molecule_ch1"))
        r["description"] = " | ".join(gel.as_list(x.get("description")))
        r["SRX"] = gel.sample_relation(x, "SRA")
        r["BioSample"] = gel.sample_relation(x, "BioSample")
        for k, v in x["characteristics"].items():
            r["ch1.%s" % k] = v
        rows.append(r)
    return pd.DataFrame(rows).fillna("")


def join_ena(df, ena_rows):
    by_srx, by_alias = {}, {}
    for e in ena_rows:
        by_srx.setdefault(e.get("experiment_accession", ""), []).append(e)
        by_alias.setdefault(e.get("sample_alias", ""), []).append(e)
    out = []
    for _, r in df.iterrows():
        runs = by_srx.get(r["SRX"]) or by_alias.get(r["GSM"]) or []
        runs = sorted(runs, key=lambda e: e["run_accession"])
        out.append(OrderedDict([
            ("ENA_runs", ";".join(e["run_accession"] for e in runs)),
            ("n_runs", len(runs)),
            ("sampleID", runs[0]["run_accession"] if len(runs) == 1 else (r["SRX"] if runs else ASK)),
            ("library_layout", ";".join(sorted({e.get("library_layout", "") for e in runs}))),
            ("read_count", sum(int(e.get("read_count") or 0) for e in runs)),
            ("base_count", sum(int(e.get("base_count") or 0) for e in runs)),
            ("fastq_ftp", ";".join(e.get("fastq_ftp", "") for e in runs)),
            ("fastq_md5", ";".join(e.get("fastq_md5", "") for e in runs)),
            ("ENA_sample_title", ";".join(sorted({e.get("sample_title", "") for e in runs}))),
        ]))
    return pd.concat([df.reset_index(drop=True), pd.DataFrame(out)], axis=1)


def propose_factors(df, cur):
    """Characteristics that vary -> f_<CleanKey>; curation 'factors' renames keys/values or excludes."""
    fcfg = cur.setdefault("factors", OrderedDict())
    constant = OrderedDict()
    for col in [c for c in df.columns if c.startswith("ch1.")]:
        key = col[4:]
        vals = list(OrderedDict.fromkeys(df[col]))
        if len(vals) < 2:
            constant[key] = vals[0] if vals else ""
            continue
        spec = fcfg.setdefault(key, OrderedDict())
        spec.setdefault("include", True)
        spec.setdefault("name", gel.clean_label(key))
        spec["name"] = gel.clean_label(spec["name"])
        vmap = spec.setdefault("values", OrderedDict())
        for v in vals:
            vmap.setdefault(v, gel.clean_label(v, prefix=spec["name"]))
            vmap[v] = gel.clean_label(vmap[v], prefix=spec["name"])  # never a leading digit
    return constant


def apply_factors(df, cur):
    names = []
    for key, spec in cur["factors"].items():
        if not spec.get("include", True) or ("ch1.%s" % key) not in df.columns:
            continue
        df["f_%s" % spec["name"]] = df["ch1.%s" % key].map(lambda v: spec["values"].get(v, ASK))
        names.append(spec["name"])
    return names


def merge_prior(df, cur, notes):
    p = cur.get("prior") or {}
    if not p.get("path"):
        return [], []
    prior = read_prior(p["path"])
    key = p.setdefault("key", "sample.id")
    match_on = p.setdefault("match_on", "title")
    idx = {r[key]: r for r in prior}
    miss_geo = [v for v in df[match_on] if v not in idx]
    miss_prior = [k for k in idx if k not in set(df[match_on])]
    if miss_geo:
        notes.append("prior: %d GEO samples without a prior row: %s" % (len(miss_geo), miss_geo))
    if miss_prior:
        notes.append("prior: %d prior rows not in GEO: %s" % (len(miss_prior), miss_prior))
    bring = p.setdefault("bring", OrderedDict())
    for src, dst in bring.items():
        df[dst] = [idx.get(v, {}).get(src, "") for v in df[match_on]]
    comp_cols, lrt_cols = [], []
    if p.setdefault("comp_columns", True):
        cols = list(prior[0].keys())
        comp_cols = sorted([c for c in cols if re.fullmatch(r"comp_\d+", c)], key=lambda c: int(c[5:]))
        lrt_cols = [c for c in cols if c.startswith("LRT_")]
        for c in comp_cols + lrt_cols:
            df[c] = [idx.get(v, {}).get(c, "") for v in df[match_on]]
    for c in ["sample.group_color", "dataseries_color"]:
        if c in prior[0]:
            vals = {r[c] for r in prior}
            if all(is_hex(v) for v in vals):
                df["prior." + c] = [idx.get(v, {}).get(c, "") for v in df[match_on]]
            else:
                notes.append("prior: column %s is not hex (%s) - not used as a palette" %
                             (c, sorted(vals)[:4]))
    return comp_cols, lrt_cols


def apply_derived(df, cur):
    names = []
    for name, spec in (cur.get("derived_factors") or {}).items():
        name = gel.clean_label(name)
        src = df[spec["from"]].astype(str)
        vals = []
        for v in src:
            hit = next((lab for pat, lab in spec["rules"] if re.search(pat, v)), ASK)
            vals.append(gel.safe_name(hit, prefix=name) if hit != ASK else hit)
        df["f_%s" % name] = vals
        names.append(name)
    return names


def partition(series):
    groups = OrderedDict()
    for i, v in enumerate(series):
        groups.setdefault(v, []).append(i)
    return sorted(tuple(g) for g in groups.values())


def propose_contrasts(df, cur, fnames):
    """Only used when no comp_ columns exist: pooled + per-stratum contrasts for two-level factors."""
    ref = cur.get("reference_levels", {})
    props, n = OrderedDict(), 0
    for f in fnames:
        levels = list(OrderedDict.fromkeys(df["f_" + f]))
        if len(levels) != 2:
            continue
        r = ref.get(f, levels[0])
        num = [l for l in levels if l != r][0]
        n += 1
        props["comp_%d" % n] = ["1_%s" % num if v == num else "2_%s" % r for v in df["f_" + f]]
        others = [o for o in fnames if o != f]
        strata = list(OrderedDict.fromkeys(tuple(df.loc[i, "f_" + o] for o in others) for i in df.index))
        for st in strata:
            lab = "_".join(st)
            col = []
            for i in df.index:
                if tuple(df.loc[i, "f_" + o] for o in others) != st:
                    col.append("")
                else:
                    v = df.loc[i, "f_" + f]
                    col.append("1_%s_%s" % (lab, num) if v == num else "2_%s_%s" % (lab, r))
            n += 1
            props["comp_%d" % n] = col
    for c, v in props.items():
        df[c] = v
    return list(props)


def contrast_summary(df, comp_cols, fcols):
    out = []
    for c in comp_cols:
        tags = sorted({t for t in df[c] if t})
        row = OrderedDict(comparisonID=c, comparison="_vs_".join(re.sub(r"^[12]_", "", t) for t in tags))
        info = []
        consts = {}
        for t in tags:
            mem = df.index[df[c] == t]
            const = OrderedDict((f, df.loc[mem[0], f]) for f in fcols if df.loc[mem, f].nunique() == 1)
            consts[t] = const
            mask = pd.Series(True, index=df.index)
            for f, v in const.items():
                mask &= df[f] == v
            complete = set(df.index[mask]) == set(mem)
            info.append("%s n=%d %s%s" % (t, len(mem), "complete" if complete else "PARTIAL",
                                          "(" + ",".join("%s=%s" % (k[2:], v) for k, v in const.items()) + ")"))
        bad = [t for t in tags if not re.match(r"^[12]_[A-Za-z]", t)]
        if bad:
            info.append("BAD TAG (must be 1_/2_ + name starting with a letter): %s" % bad)
        if len(tags) != 2:
            info.append("EXPECTED exactly one 1_ and one 2_ tag, found %s" % tags)
        if len(tags) == 2:
            a, b = (consts[t] for t in tags)
            row["differs_in"] = ",".join(k[2:] for k in a if k in b and a[k] != b[k]) or "(none shared)"
            row["held_constant"] = ",".join("%s=%s" % (k[2:], a[k]) for k in a if k in b and a[k] == b[k])
        row["n_1"] = int(sum(df[c].str.startswith("1_")))
        row["n_2"] = int(sum(df[c].str.startswith("2_")))
        row["check"] = " ; ".join(info)
        out.append(row)
    return pd.DataFrame(out)


def build(cur):
    """Everything propose and emit share. Returns (df, ctx). Deterministic for a given curation + cache."""
    notes = []
    target, soft, sources = resolve_series(cur)
    s = soft["series"]
    rel = gel.relation_ids(s)
    df = geo_table(soft)
    ena_acc = cur.get("ena_accession") or rel.get("bioproject") or rel.get("sra_study")
    ena_rows, ena_url = gel.fetch_ena_filereport(ena_acc, cur["cache"])
    sources.append({"what": "ENA filereport read_run", "accession": ena_acc, "url": ena_url,
                    "local": os.path.join(cur["cache"], "%s.ena_filereport.tsv" % ena_acc),
                    "sha256": sha256(os.path.join(cur["cache"], "%s.ena_filereport.tsv" % ena_acc)),
                    "retrieved": now(), "n_runs": len(ena_rows)})
    df = join_ena(df, ena_rows)
    mism = df.index[(df["ENA_sample_title"] != "") & (df["ENA_sample_title"] != df["title"])]
    notes.append("ENA sample_title == GEO title for %d/%d samples%s" % (
        len(df) - len(mism), len(df), "" if not len(mism) else " - MISMATCH %s" % list(df.loc[mism, "GSM"])))
    if (df["n_runs"] == 0).any():
        notes.append("ENA: no run for %s" % list(df.loc[df["n_runs"] == 0, "GSM"]))
    if (df["n_runs"] > 1).any():
        notes.append("ENA: several runs per sample for %s - sampleID set to the SRX; nf-core needs one row "
                     "per run" % list(df.loc[df["n_runs"] > 1, "GSM"]))

    # names
    df["original.sample.name"] = df["title"]
    sid_from = cur.setdefault("sample_id_from", "title")
    df["sample.id"] = [gel.safe_name(v) for v in df[sid_from]]
    changed = df.index[df["sample.id"] != df[sid_from]]
    if len(changed):
        notes.append("sample.id cleaned from %s for %d samples (e.g. %r -> %r)" %
                     (sid_from, len(changed), df.loc[changed[0], sid_from], df.loc[changed[0], "sample.id"]))
    if df["sample.id"].duplicated().any():
        notes.append("DUPLICATED sample.id: %s" % list(df.loc[df["sample.id"].duplicated(), "sample.id"]))

    constant = propose_factors(df, cur)
    geo_f = apply_factors(df, cur)
    comp_cols, prior_lrt = merge_prior(df, cur, notes)
    der_f = apply_derived(df, cur)
    order = cur.get("factor_order") or (geo_f + der_f)
    cur["factor_order"] = [gel.clean_label(f) for f in order]
    fnames = [f for f in cur["factor_order"] if "f_" + f in df.columns]
    fcols = ["f_" + f for f in fnames]

    # LRT
    lrt = cur.setdefault("lrt_factors", geo_f)
    for f in lrt:
        df["LRT_" + gel.clean_label(f)] = df["f_" + gel.clean_label(f)]
    lrt_cols = list(OrderedDict.fromkeys(["LRT_" + gel.clean_label(f) for f in lrt] + prior_lrt))

    # contrasts
    mode = cur.setdefault("contrasts", "prior" if comp_cols else "propose")
    if mode == "propose" and not comp_cols:
        comp_cols = propose_contrasts(df, cur, [f for f in geo_f])
        notes.append("contrasts PROPOSED automatically (%d) - the analyst must accept or edit them" % len(comp_cols))
    elif mode == "none":
        df.drop(columns=comp_cols, inplace=True)
        comp_cols = []

    # groups
    df["group.from.factors"] = ["_".join(df.loc[i, c] for c in fcols if c[2:] in geo_f) for i in df.index]
    df["group.from.source_name"] = [gel.safe_name(v) for v in df["source_name"]]
    grp_rule = cur.setdefault("sample_group_from", "sample.id_strip_replicate")
    if grp_rule == "sample.id_strip_replicate":
        df["sample.group"] = [re.sub(STRIP_REP, "", v) for v in df["sample.id"]]
    else:
        df["sample.group"] = df[grp_rule]
    pg = partition(df["sample.group"])
    flags = []
    flags.append("sample.group partition %s factor combination" %
                 ("==" if pg == partition(df["group.from.factors"]) else "DIFFERS FROM"))
    flags.append("sample.group partition %s source_name" %
                 ("==" if pg == partition(df["group.from.source_name"]) else "DIFFERS FROM"))
    if any(re.match(r"^\d", g) for g in df["sample.group"]):
        flags.append("sample.group starting with a digit")
    notes.extend(flags)
    ds = cur.setdefault("dataseries_from", fcols[0] if fcols else "")
    df["dataseries"] = df[ds].str.replace(" ", "") if ds else ASK

    # colours
    groups = list(OrderedDict.fromkeys(df["sample.group"]))
    series = list(OrderedDict.fromkeys(df["dataseries"]))
    col = cur.setdefault("colors", OrderedDict())
    if not col.get("sample_group_color"):
        if "prior.sample.group_color" in df.columns:
            col["sample_group_color"] = OrderedDict(zip(df["sample.group"], df["prior.sample.group_color"]))
            col["source"] = "taken from the prior in-house design file"
        else:
            sg = OrderedDict()
            for si, ser in enumerate(series):
                fam = HUE_FAMILIES[si % len(HUE_FAMILIES)]
                gs = list(OrderedDict.fromkeys(df.loc[df["dataseries"] == ser, "sample.group"]))
                for gi, g in enumerate(gs):
                    sg[g] = fam[gi % len(fam)]
            col["sample_group_color"] = sg
            col["source"] = "automatic hue-family palette (one family per dataseries)"
        col["status"] = "PROVISIONAL - needs analyst confirmation"
    if not col.get("dataseries_color"):
        col["dataseries_color"] = OrderedDict((ser, HUE_FAMILIES[i % len(HUE_FAMILIES)][0])
                                              for i, ser in enumerate(series))
    df["sample.group_color"] = [col["sample_group_color"].get(g, ASK) for g in df["sample.group"]]
    df["dataseries_color"] = [col["dataseries_color"].get(d, ASK) for d in df["dataseries"]]

    ctx = dict(target=target, soft=soft, sources=sources, rel=rel, constant=constant, notes=notes,
               fnames=fnames, fcols=fcols, geo_f=geo_f, der_f=der_f, lrt_cols=lrt_cols, comp_cols=comp_cols,
               groups=groups, series=series, ena_acc=ena_acc)
    return df, ctx


def review_frame(df, ctx, cur):
    bring = list((cur.get("prior") or {}).get("bring", {}).values())
    cols = (["GSM", "title", "source_name", "sampleID", "ENA_runs", "library_layout", "read_count",
             "sample.id", "sample.group", "dataseries", "group.from.factors"] + bring + ctx["fcols"]
            + ctx["lrt_cols"] + ctx["comp_cols"] + ["sample.group_color", "dataseries_color"])
    cols = [c for c in OrderedDict.fromkeys(cols) if c in df.columns]
    r = df[cols].copy()
    r.insert(0, "row", range(1, len(r) + 1))
    return r


def frame_hash(frame):
    return hashlib.sha256(frame.to_csv(sep="\t", index=False).encode()).hexdigest()


def run_checks(df, ctx, cur, summ):
    exp = cur.get("expect") or {}
    res = OrderedDict()
    res["n_samples"] = len(df)
    res["group_sizes"] = OrderedDict((g, int((df["sample.group"] == g).sum())) for g in ctx["groups"])
    res["ASK_cells"] = int(sum((df[c].astype(str) == ASK).sum()
                               for c in ["sampleID", "sample.id"] + ctx["fcols"] + ctx["lrt_cols"]))
    fails = []
    if "n_samples" in exp and exp["n_samples"] != len(df):
        fails.append("n_samples %d != %d" % (len(df), exp["n_samples"]))
    if "n_groups" in exp and exp["n_groups"] != len(ctx["groups"]):
        fails.append("n_groups %d != %d" % (len(ctx["groups"]), exp["n_groups"]))
    if "group_size" in exp:
        bad = {g: n for g, n in res["group_sizes"].items() if n != exp["group_size"]}
        if bad:
            fails.append("group sizes != %d: %s" % (exp["group_size"], bad))
    for cid, (n1, n2) in (exp.get("comp_counts") or {}).items():
        row = summ[summ["comparisonID"] == cid]
        if row.empty or (int(row["n_1"].iloc[0]), int(row["n_2"].iloc[0])) != (n1, n2):
            fails.append("%s counts %s != (%d, %d)" % (cid, None if row.empty else
                                                      (int(row["n_1"].iloc[0]), int(row["n_2"].iloc[0])), n1, n2))
    if len(summ):
        for _, r in summ.iterrows():
            if "PARTIAL" in r["check"] or "BAD TAG" in r["check"] or "EXPECTED" in r["check"]:
                fails.append("%s: %s" % (r["comparisonID"], r["check"]))
    if res["ASK_cells"]:
        fails.append("%d ASK cells in sampleID/sample.id/f_/LRT_ columns" % res["ASK_cells"])
    if df["sample.id"].duplicated().any() or df["sampleID"].duplicated().any():
        fails.append("duplicated sample.id or sampleID")
    if any(re.match(r"^\d", str(v)) for c in ctx["fcols"] for v in df[c]):
        fails.append("factor level starting with a digit")
    res["failures"] = fails
    res["passed"] = not fails
    return res


# --------------------------------------------------------------------------------------------- propose
def review_paths(cur, args):
    pid = cur.get("project_id") or cur["gse"]
    rev = getattr(args, "review_out", None) or cur.get("review_table") or \
        os.path.join(os.getcwd(), "design_review_%s.tsv" % pid)
    base = re.sub(r"\.tsv$", "", rev)
    return rev, base + ".contrasts.tsv", base + ".state.json"


def cmd_propose(args):
    cur = load_curation(args)
    df, ctx = build(cur)
    rev, rev_c, rev_s = review_paths(cur, args)
    cur["review_table"] = os.path.abspath(rev)
    frame = review_frame(df, ctx, cur)
    summ = contrast_summary(df, ctx["comp_cols"], ctx["fcols"])
    checks = run_checks(df, ctx, cur, summ)
    os.makedirs(os.path.dirname(os.path.abspath(rev)), exist_ok=True)
    frame.to_csv(rev, sep="\t", index=False)
    summ.to_csv(rev_c, sep="\t", index=False)
    draft = getattr(args, "draft_out", None) or re.sub(r"\.tsv$", ".curation.draft.json", rev)
    with open(draft, "w") as fh:
        json.dump(cur, fh, indent=2)
        fh.write("\n")
    with open(rev_s, "w") as fh:
        json.dump({"review_table": os.path.abspath(rev), "review_sha256": frame_hash(frame),
                   "written": now(), "series": ctx["target"]}, fh, indent=2)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 60)
    pd.set_option("display.max_rows", 500)
    print("=" * 30, "REVIEW", ctx["target"], "=" * 30)
    print(frame.drop(columns=["ENA_runs"], errors="ignore").to_string(index=False))
    print("-" * 30, "factors")
    for f in ctx["fcols"]:
        print("  %-14s %s" % (f, {k: int(v) for k, v in df[f].value_counts(sort=False).items()}))
    print("  constant GEO characteristics:", dict(ctx["constant"]))
    print("-" * 30, "contrasts (%s)" % cur["contrasts"])
    print(summ.to_string(index=False) if len(summ) else "  none")
    print("-" * 30, "notes")
    for n in ctx["notes"]:
        print("  -", n)
    print("-" * 30, "checks:", "PASSED" if checks["passed"] else "FAILED", checks["failures"])
    print("\nwritten (review only, nothing final):\n ", rev, "\n ", rev_c, "\n ", draft)
    print("NEXT: the analyst reads the review; edit the curation file if needed; then\n"
          "  create_design_from_geo.py emit --curation <id>.geo_curation.json --confirmed")


# ------------------------------------------------------------------------------------------------ emit
def build_answers(df, ctx, cur):
    s, soft = ctx["soft"]["series"], ctx["soft"]
    samples = soft["samples"]
    proc = gel.processing_facts(samples)
    contact = OrderedDict((k, gel.first(s.get("contact_" + k))) for k in
                          ["name", "email", "laboratory", "department", "institute", "country"])
    contact["name"] = contact["name"].replace(",,", " ").replace(",", " ").strip()
    contributors = [c.replace(",,", " ").replace(",", " ").strip() for c in gel.as_list(s.get("contributor"))]
    layout = sorted(set(df["library_layout"]))
    org = sorted(set(df["organism"]))
    rl = (df["base_count"].sum() / df["read_count"].sum()) if df["read_count"].sum() else 0
    pid = cur.get("project_id") or ctx["target"]
    a = OrderedDict()
    a["_comment"] = ("Pre-filled from GEO/ENA by bulkRNAseq-prep-create-design-file-from-GEO; every ASK must be "
                     "answered by the analyst. Input of create_design_files.py (bulkRNAseq-main-create-design-file).")
    a["project"] = OrderedDict([
        ("lims_id", pid), ("project_id", pid),
        ("labname", contact["laboratory"] or ASK), ("scientist", ASK), ("analyst", ASK),
        ("organization", contact["institute"] or ASK),
        ("biologic_project_name", ASK), ("biologic_project_id", ASK),
        ("experiment_title", gel.first(s.get("title")) or ASK),
        ("experiment_description", "\n\n".join(gel.as_list(s.get("summary"))) or ASK),
        ("overall_design", "\n\n".join(gel.as_list(s.get("overall_design"))) or ASK),
        ("experiment_type", "bulk_rna_seq"),
        ("species", org[0].lower().replace(" ", "_") if len(org) == 1 else ASK),
        ("genome_build", ASK), ("release", ASK),
        ("genome_note", "genome/annotation of the RE-analysis is an analyst decision; the original processing "
                        "is recorded under geo.original_processing"),
        ("paired_end", (layout == ["PAIRED"]) if layout in (["PAIRED"], ["SINGLE"]) else ASK),
        ("pubmed_id", gel.first(s.get("pubmed_id")) or ASK),
        ("scientist_candidates_from_geo", contributors),
    ])
    a["geo"] = OrderedDict([
        ("series", ctx["target"]), ("queried_accession", cur["gse"]),
        ("superseries", ctx["rel"].get("superseries", [])),
        ("bioproject", ctx["rel"].get("bioproject", "")), ("sra_study", ctx["rel"].get("sra_study", "")),
        ("platform", ", ".join("%s (%s)" % (k, gel.first(v.get("title"))) for k, v in soft["platforms"].items())),
        ("instrument", ", ".join(sorted(set(df["instrument_model"])))),
        ("status", gel.first(s.get("status"))), ("submission_date", gel.first(s.get("submission_date"))),
        ("last_update_date", gel.first(s.get("last_update_date"))),
        ("contributors", contributors), ("contact", contact),
        ("constant_characteristics", ctx["constant"]),
        ("extract_protocol", gel.as_list(samples[0].get("extract_protocol_ch1"))),
        ("original_processing", OrderedDict([
            ("genome_build", proc.get("genome_build", "") or ASK),
            ("ensembl_release", proc.get("ensembl_release", "") or ASK),
            ("tools", OrderedDict((k, v) for k, v in proc.items() if k not in ("genome_build", "ensembl_release"))),
            ("data_processing", gel.as_list(samples[0].get("data_processing"))),
            ("supplementary_files", gel.as_list(s.get("supplementary_file"))),
        ])),
    ])
    fq = cur.get("fastq") or {}
    a["input_mode"] = OrderedDict([
        ("start_from", "fastq"),
        ("reason", "public data: raw reads from ENA/SRA (%s), re-processed in this project" % ctx["ena_acc"]),
        ("fastq_dir", fq.get("dir", ASK)), ("quantification_level", "gene"),
        ("counts_out", "data/rsem.count.txt"), ("tpm_out", "data/dfTPM.txt"),
        ("rename_rule", "nf-core samplesheet written in the sample.id names; count columns carry them"),
        ("order_rule", "columns re-ordered into the design-table row order (= GEO sample order)"),
    ])
    a["sequencing"] = OrderedDict([
        ("source", "ENA filereport %s" % ctx["ena_acc"]), ("n_runs", int(df["n_runs"].sum())),
        ("library_layout", ";".join(layout)), ("instrument", ", ".join(sorted(set(df["instrument_model"])))),
        ("mean_read_length", round(rl, 1)), ("reads_min", int(df["read_count"].min())),
        ("reads_max", int(df["read_count"].max())), ("pipeline", ASK),
    ])
    a["design"] = OrderedDict([
        ("sample_group_from", cur["sample_group_from"]), ("dataseries_from", cur["dataseries_from"]),
        ("passthrough_columns", cur.get("passthrough_columns", ["GSM"])),
        ("factor_order", cur["factor_order"]), ("lrt_factors", cur["lrt_factors"]),
        ("contrast_source", cur["contrasts"]),
    ])
    a["colors"] = OrderedDict([
        ("status", cur["colors"].get("status", ASK)), ("source", cur["colors"].get("source", ASK)),
        ("sample_group_color", OrderedDict((g, cur["colors"]["sample_group_color"].get(g, ASK)) for g in ctx["groups"])),
        ("dataseries_color", OrderedDict((d, cur["colors"]["dataseries_color"].get(d, ASK)) for d in ctx["series"])),
    ])
    if cur.get("model_overrides"):
        a["model_overrides"] = cur["model_overrides"]
    a["database"] = OrderedDict([("primDataDB", ASK), ("experiment_type", "bulk_rna_seq"),
                                 ("calculate_DGE", bool(ctx["comp_cols"])), ("calculate_LRT", bool(ctx["lrt_cols"]))])
    a = deep_merge(a, cur.get("answers_overrides"))
    return a


def load_main_module(path):
    spec = importlib.util.spec_from_file_location("create_design_files_main", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def cmd_emit(args):
    if not args.confirmed:
        raise SystemExit("emit writes final files: run 'propose', let the analyst read the review table, then "
                         "re-run emit with --confirmed")
    cur = load_curation(args)
    df, ctx = build(cur)
    rev, rev_c, rev_s = review_paths(cur, args)
    frame = review_frame(df, ctx, cur)
    if not os.path.exists(rev_s):
        raise SystemExit("no review state %s - run propose first" % rev_s)
    state = json.load(open(rev_s))
    if state["review_sha256"] != frame_hash(frame):
        raise SystemExit("the table differs from the reviewed one (%s) - re-run propose and review again" % rev)
    summ = contrast_summary(df, ctx["comp_cols"], ctx["fcols"])
    checks = run_checks(df, ctx, cur, summ)
    if not checks["passed"] and not args.allow_failed_checks:
        raise SystemExit("checks failed, nothing written: %s" % checks["failures"])

    pid = cur.get("project_id") or ctx["target"]
    design_dir = os.path.abspath(args.design_dir or cur["design_dir"])
    base_fn = os.path.abspath(args.base_out or cur["base_sheet"])
    main_script = args.main_script or cur.get("main_script") or DEFAULT_MAIN
    if not os.path.exists(main_script):
        raise SystemExit("main module script not found: %s (port bulkRNAseq-main-create-design-file into this "
                         "repo or pass --main-script)" % main_script)
    os.makedirs(design_dir, exist_ok=True)
    os.makedirs(os.path.dirname(base_fn), exist_ok=True)

    # (i) base sheet in the column contract of bulkRNAseq-main-create-design-file
    passthrough = [c for c in cur.get("passthrough_columns", ["GSM"]) if c in df.columns]
    lead = ["sampleID", "sample.id", "original.sample.name"]
    extra = ["sample.group", "dataseries", "source_name", "SRX", "BioSample", "ENA_runs", "library_layout",
             "read_count", "group.from.factors", "group.from.source_name"]
    bring = list((cur.get("prior") or {}).get("bring", {}).values())
    cols = list(OrderedDict.fromkeys(lead + passthrough + bring + ctx["fcols"] + ctx["lrt_cols"]
                                     + ctx["comp_cols"] + extra))
    cols = [c for c in cols if c in df.columns]
    base = df[cols].copy()
    base.to_csv(base_fn, sep="\t", index=False, quoting=csv.QUOTE_ALL)

    # (ii) answers
    answers = build_answers(df, ctx, cur)
    ans_fn = os.path.join(design_dir, "%s.answers.json" % pid)
    with open(ans_fn, "w") as fh:
        json.dump(answers, fh, indent=2, ensure_ascii=False)
        fh.write("\n")

    # main module, unmodified
    cmd = [sys.executable, main_script, "--base", base_fn, "--meta", ans_fn, "--outdir", design_dir]
    p = subprocess.run(cmd, capture_output=True, text=True)
    print(p.stdout.strip())
    if p.returncode:
        raise SystemExit("create_design_files.py failed:\n" + p.stderr)
    mm = load_main_module(main_script)
    dt_fn = os.path.join(design_dir, "design.table.txt")
    rows = mm.read_table(dt_fn)
    by_sid = {r["sample.id"]: r for r in df.to_dict("records")}
    if passthrough:
        old = list(rows[0].keys())
        i = old.index("sample.id") + 1
        new_cols = old[:i] + passthrough + old[i:]
        for r in rows:
            for c in passthrough:
                r[c] = str(by_sid[r["sample.id"]][c])
        mm.write_quoted_tsv(dt_fn, new_cols, rows)
        print("added pass-through columns to design.table.txt:", passthrough)

    # colour sheet
    col_fn = os.path.join(design_dir, "sample.name.and.group.colors.csv")
    with open(col_fn, "w", newline="") as fh:
        w = csv.writer(fh, quoting=csv.QUOTE_ALL, lineterminator="\n")
        w.writerow(["sample_group", "sampleName", "groupColor", "sampleColor"])
        for g in ctx["groups"]:
            mem = [r for r in rows if r["sample.group"] == g]
            n = len(mem)
            for k, r in enumerate(mem):
                t = 0 if n == 1 else -0.35 + 0.7 * k / (n - 1)
                gc = r["sample.group_color"]
                w.writerow([g, r["sample.id"], gc, shade(gc, t) if is_hex(gc) else ASK])

    # nf-core samplesheet stub
    fq = cur.get("fastq") or {}
    ss_fn = os.path.join(design_dir, "%s.nfcore_samplesheet.csv" % pid)
    missing_fq = 0
    with open(ss_fn, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["sample", "fastq_1", "fastq_2", "strandedness"])
        for r in rows:
            f1 = os.path.join(fq.get("dir", ASK), fq.get("pattern_1", "{sample.id}.fastq.gz")
                              .replace("{sample.id}", r["sample.id"]).replace("{sampleID}", r["sampleID"]))
            f2 = ""
            if answers["project"].get("paired_end") is True:
                f2 = os.path.join(fq.get("dir", ASK), fq.get("pattern_2", "{sample.id}_R2.fastq.gz")
                                  .replace("{sample.id}", r["sample.id"]).replace("{sampleID}", r["sampleID"]))
            missing_fq += not os.path.exists(f1)
            w.writerow([r["sample.id"], f1, f2, fq.get("strandedness", "auto")])

    # (iii) provenance
    fields = OrderedDict([
        ("sampleID", "ENA run_accession (one run per GSM), joined by Sample_relation SRA=experiment_accession, "
                     "fallback sample_alias=GSM"),
        ("sample.id", "GEO Sample_%s, cleaned with safe_name" % cur["sample_id_from"]),
        ("original.sample.name", "GEO Sample_title"),
        ("GSM", "GEO ^SAMPLE accession"),
        ("sample.group", "main-module rule %s" % cur["sample_group_from"]),
        ("dataseries", cur["dataseries_from"]),
    ])
    for key, spec in cur["factors"].items():
        if spec.get("include", True):
            fields["f_" + spec["name"]] = "GEO Sample_characteristics_ch1 '%s' mapped %s" % (key, dict(spec["values"]))
    for name, spec in (cur.get("derived_factors") or {}).items():
        fields["f_" + name] = "derived from %s by rules %s" % (spec["from"], spec["rules"])
    for c in ctx["lrt_cols"]:
        fields[c] = "= f_%s" % c[4:]
    p_cfg = cur.get("prior") or {}
    for src, dst in p_cfg.get("bring", {}).items():
        fields[dst] = "prior design file column '%s' (joined %s == prior %s)" % (src, p_cfg.get("match_on"), p_cfg.get("key"))
    for c in ctx["comp_cols"]:
        fields[c] = ("prior design file column %s" % c) if cur["contrasts"] == "prior" else "PROPOSED by this module"
    prov = OrderedDict([
        ("generated", now()), ("generator", "bulkRNAseq-prep-create-design-file-from-GEO/scripts/create_design_from_geo.py"),
        ("generator_sha256", sha256(os.path.abspath(__file__))),
        ("main_module_script", os.path.abspath(main_script)), ("main_module_script_sha256", sha256(main_script)),
        ("series", ctx["target"]), ("queried", cur["gse"]), ("sources", ctx["sources"]),
        ("prior_design_file", ({"path": os.path.abspath(p_cfg["path"]), "sha256": sha256(p_cfg["path"]),
                                "key": p_cfg.get("key"), "match_on": p_cfg.get("match_on"),
                                "access": "read-only"} if p_cfg.get("path") else None)),
        ("curation_file", {"path": os.path.abspath(args.curation), "sha256": sha256(args.curation)}
         if args.curation else None),
        ("review", {"table": os.path.abspath(rev), "contrasts": os.path.abspath(rev_c),
                    "sha256": state["review_sha256"], "confirmed": "emit --confirmed at %s" % now()}),
        ("column_sources", fields),
        ("geo_fields_read", ["Series_title", "Series_summary", "Series_overall_design", "Series_pubmed_id",
                             "Series_contributor", "Series_contact_*", "Series_relation", "Series_supplementary_file",
                             "Platform_title", "Sample_title", "Sample_source_name_ch1", "Sample_organism_ch1",
                             "Sample_characteristics_ch1", "Sample_molecule_ch1", "Sample_extract_protocol_ch1",
                             "Sample_data_processing", "Sample_instrument_model", "Sample_library_*",
                             "Sample_relation", "Sample_description"]),
        ("ena_fields_read", gel.ENA_FIELDS),
        ("notes", ctx["notes"]), ("checks", checks),
        ("geo_ena_sample_table", os.path.join(design_dir, "%s.geo_samples.tsv" % pid)),
    ])
    df.drop(columns=[c for c in df.columns if c.startswith("prior.")]).to_csv(
        prov["geo_ena_sample_table"], sep="\t", index=False)
    prov_fn = os.path.join(design_dir, "%s.geo_provenance.json" % pid)
    with open(prov_fn, "w") as fh:
        json.dump(prov, fh, indent=2, ensure_ascii=False)
        fh.write("\n")

    # post-checks on what the main module wrote
    mt = mm.read_table(os.path.join(design_dir, "model.table.txt"))
    post = OrderedDict(design_rows=len(rows),
                       design_columns=[c.strip('"') for c in open(dt_fn).readline().rstrip("\n").split("\t")],
                       model_rows=len(mt), order_kept=[r["sample.id"] for r in rows] == list(df["sample.id"]),
                       fastq_missing_now=missing_fq)
    print("written", base_fn)
    print("written", ans_fn)
    print("written", col_fn)
    print("written", ss_fn, "(%d FASTQ paths not present yet)" % missing_fq)
    print("written", prov_fn)
    print("post-checks:", json.dumps(post))
    print("checks:", "PASSED" if checks["passed"] else "FAILED %s" % checks["failures"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ["inspect", "propose", "emit"]:
        p = sub.add_parser(name)
        p.add_argument("--curation", help="<id>.geo_curation.json (analyst decisions; see templates/)")
        p.add_argument("--gse")
        p.add_argument("--subseries", help="SubSeries to use when --gse is a SuperSeries")
        p.add_argument("--cache", help="download cache for SOFT / ENA files")
        p.add_argument("--project-id", dest="project_id")
        p.add_argument("--prior", help="prior in-house design file (tsv/csv)")
        if name in ("propose", "emit"):
            p.add_argument("--review-out", help="review table TSV (default ./design_review_<id>.tsv)")
        if name == "propose":
            p.add_argument("--draft-out")
        if name == "emit":
            p.add_argument("--confirmed", action="store_true", help="the analyst has read the review table")
            p.add_argument("--design-dir")
            p.add_argument("--base-out")
            p.add_argument("--main-script", help="create_design_files.py of bulkRNAseq-main-create-design-file")
            p.add_argument("--allow-failed-checks", action="store_true")
    a = ap.parse_args()
    {"inspect": cmd_inspect, "propose": cmd_propose, "emit": cmd_emit}[a.cmd](a)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""check_links.py - every bioLOGIC link in the rendered report must resolve against the uploaded tables
(skill bulkRNAseq-main-build-biologic-website). Standard library only.

    python check_links.py pre  --settings <settings.json> --html html_local/<book> --tables workdir/02_biologic_website
    python check_links.py live --settings <settings.json> --html html_local/<book> [--workers 16]

pre : scatterplot axes are columns of <main>.tsv and a scatterplot cat_id (gene-set highlight, e.g. the MA / volcano
      links of every GSEA table row) is a row of <categories>.tsv; PCA axes are columns of <pca>.tsv; category ids are rows of
      <categories>.tsv; gene-view genes are symbols of <main>.tsv; norm_counts_<sample_id> exist for every design
      sample (the R-download example); every lg10p column >= 0 (volcano y axis); no empty lg10p and lg10p 0 -> logFC 0 (0/0 display rule); lg2_avg_* row-scaled (lg2.row.avg, |x| <= 4); column names <= 64 characters. Writes precheck.json; exit 1 on any miss.
live: HTTP status of every unique link (after upload) plus the tab pages; writes live_check.json.
"""
import argparse, collections, concurrent.futures as cf, csv, glob, json, os, re, sys, urllib.parse as up, urllib.request

csv.field_size_limit(10**9)


def links(html_dir, site):
    out = collections.Counter()
    for f in glob.glob(os.path.join(html_dir, "*.htm*")):
        # links inside interactive (DT) tables sit in the widget's JSON: undo JSON escapes of & and / too
        t = open(f, errors="replace").read().replace("&amp;", "&").replace("\\u0026", "&").replace("\\/", "/")
        for u in re.findall(re.escape(site) + r'/[^"\'<>\s\\]+', t):
            out[u] += 1
    return out


def header(p):
    with open(p) as fh:
        return next(csv.reader(fh, delimiter="\t"))


def column(p, name):
    with open(p) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return {row[name] for row in r}


def pre(a):
    s = json.load(open(a.settings)); w = s["biologic"]["website"]; T = w["tables"]; pid = s["project_id"]
    tb = lambda k: os.path.join(a.tables, T[k] + ".tsv")
    main_cols = set(header(tb("main"))); pca_cols = set(header(tb("pca")))
    cats = column(tb("categories"), "cat_id"); sym = "mgi_symbol" if "mgi_symbol" in main_cols else "hgnc_symbol"
    genes = column(tb("main"), sym); design = column(tb("design"), "sample_id")
    L = links(a.html, w["site_url"]); miss = collections.defaultdict(list); n = collections.Counter()
    for u in L:
        pu = up.urlparse(u); parts = pu.path.strip("/").split("/"); qs = up.parse_qs(pu.query)
        if parts[0] == "mdata":
            continue
        if parts[0] != pid:
            miss["wrong_project"].append(u); continue
        kind = parts[1] if len(parts) > 1 else ""
        n[kind] += 1
        if kind == "scatterplot":
            for ax in qs.get("x_axis", []) + qs.get("y_axis", []):
                if ax not in main_cols: miss["scatter_axis"].append(ax)
            for c in qs.get("cat_id", []):          # gene set highlighted in the scatterplot
                n["scatterplot_cat_id"] += 1
                if c not in cats: miss["scatter_cat_id"].append(c)
        elif kind == "pca":
            for ax in qs.get("x_axis", []) + qs.get("y_axis", []):
                if ax not in pca_cols: miss["pca_axis"].append(ax)
        elif kind == "category-view" and len(parts) > 2:
            if up.unquote(parts[2]) not in cats: miss["cat_id"].append(parts[2])
        elif kind == "gene-view":
            for g in qs.get("gene", []):
                if g not in genes: miss["gene"].append(g)
    nc = [f"norm_counts_{x}" for x in design if f"norm_counts_{x}" not in main_cols]
    if nc: miss["norm_counts_for_design_sample"] = nc
    # volcano y axes must be unsigned: every lg10p column >= 0
    with open(tb("main")) as fh:
        rd = csv.DictReader(fh, delimiter="\t"); l10 = [c for c in rd.fieldnames if "_lg10p_" in c]; negc = set()
        for row in rd:
            for c in l10:
                v = row[c]
                if v not in ("", "NA", "NaN") and float(v) < 0: negc.add(c)
    if negc: miss["lg10p_negative"] = sorted(negc)
    # volcano display rule: no empty lg10p, and lg10p 0 <=> logFC 0 is required for every comparison
    with open(tb("main")) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        pairs = [(c, c.replace("_lg10p_", "_logFC_")) for c in rd.fieldnames if "_lg10p_" in c and c.replace("_lg10p_", "_logFC_") in rd.fieldnames]
        lone = [c for c in rd.fieldnames if c.startswith("contrast_L_lg10p_")]; bad = set()
        for row in rd:
            for c, f in pairs:
                if row[c] in ("", "NA", "NaN") or (float(row[c]) == 0 and row[f] not in ("0", "0.0")): bad.add(c)
            for c in lone:
                if row[c] in ("", "NA", "NaN"): bad.add(c)
    if bad: miss["volcano_zero_rule"] = sorted(bad)
    # heatmap rule: lg2_avg_<sample> are row-averaged log2 values (lg2.row.avg), finite and within [-4, 4],
    # and not all >= 0 (unscaled log2 expression would be)
    with open(tb("main")) as fh:
        rd = csv.DictReader(fh, delimiter="\t"); la = [c for c in rd.fieldnames if c.startswith("lg2_avg_")]
        badh = set(); nneg = 0
        for row in rd:
            for c in la:
                v = row[c]
                if v in ("", "NA", "NaN") or abs(float(v)) > 4: badh.add(c)
                elif float(v) < 0: nneg += 1
    if la and (badh or nneg == 0): miss["lg2_avg_not_row_scaled"] = sorted(badh) or la[:3]
    long = [c for c in main_cols if len(c) > 64]
    if long: miss["column_name_over_64"] = long
    res = {"links_by_kind": dict(n), "n_unique_links": len(L), "missing": {k: sorted(set(v))[:50] for k, v in miss.items()},
           "ok": not miss}
    json.dump(res, open(os.path.join(a.tables, "precheck.json"), "w"), indent=1); print(json.dumps(res, indent=1))
    return 0 if res["ok"] else 1


def status(u, timeout=30):
    try:
        req = urllib.request.Request(u, method="GET")
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return u, r.status, r.geturl()
    except urllib.error.HTTPError as e:
        return u, e.code, ""
    except Exception as e:
        return u, -1, str(e)[:80]


def live(a):
    s = json.load(open(a.settings)); w = s["biologic"]["website"]
    L = list(links(a.html, w["site_url"]))
    L += [w["web_url"] + t for t in w["tabs"]] + [f'{w["site_url"]}/{s["project_id"]}/report']
    with cf.ThreadPoolExecutor(a.workers) as ex:
        R = list(ex.map(status, sorted(set(L))))
    # a heavily loaded viewer can time out under parallel requests: retry timeouts / connection errors (-1) once,
    # one at a time with a longer timeout, and record how many needed it
    retry = [u for u, c, _ in R if c == -1]
    if retry:
        again = {u: status(u, timeout=90) for u in retry}
        R = [again.get(u, (u, c, f)) for u, c, f in R]
    codes = collections.Counter(c for _, c, _ in R)
    res = {"n": len(R), "codes": {str(k): v for k, v in codes.items()}, "retried_after_timeout": len(retry),
           "not_200": [{"url": u, "code": c, "final": f} for u, c, f in R if c != 200][:100]}
    json.dump(res, open(os.path.join(a.out or ".", "live_check.json"), "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("n", "codes")}, indent=1))
    return 0 if set(codes) == {200} else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["pre", "live"])
    ap.add_argument("--settings", required=True); ap.add_argument("--html", required=True)
    ap.add_argument("--tables"); ap.add_argument("--out"); ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args(); sys.exit(pre(a) if a.mode == "pre" else live(a))

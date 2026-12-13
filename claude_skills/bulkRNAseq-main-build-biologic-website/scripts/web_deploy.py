#!/usr/bin/env python3
"""web_deploy.py - publish a rendered bulk RNA-seq report to the bioLOGIC web folder
(skill bulkRNAseq-main-build-biologic-website). Standard library only.

    python web_deploy.py --settings design/<id>.analysis.settings.json --src html_local/<book> [--dry-run]

Rules of the bioLOGIC web folder (<web_folder> = .../bioLOGIC_external/data/<id>/html, served as
<site>/mdata/<id>/html/):
  * every TOP-LEVEL .html becomes a navigation tab named after the file - so only the pages listed in
    biologic.website.tabs are published as .html; any other top-level .html is published as .htm (links rewritten);
  * index.html redirect stubs, site_libs/ and search.json are not published;
  * if the settings record names a code repository (reproducibility.git_repo_url), a redirect page
    GitHub_Repo.html is written, which becomes a "GitHub_Repo" tab (house default);
  * an existing web folder is never overwritten: it is renamed to html_bak_<stamp> first;
  * folders 2775, files 664 (the web server user reads them).
Several books (main report + analysis modules, e.g. a coverage book) share one web folder: publish each with its
own --src. Every publish records its files in the marker (per-source manifest); a publish that would overwrite a
file belonging to ANOTHER source is refused (rename the module's figure / table / page bases instead). The tab
page of a module must be listed in biologic.website.tabs, and the Report text must get the module's intro
paragraph (biologic_operational.R::bl_report_modules, STEP=report_modules) - a new tab without it is incomplete.
"""
import argparse, json, os, re, shutil, sys, time
from pathlib import Path

SKIP = {"index.html", "search.json"}
SKIP_DIRS = {"site_libs", ".quarto"}
GITHUB_TAB = "GitHub_Repo.html"
MARKER = ".biologic_web_deploy"   # written into a folder this script created; a re-publish updates it in place


def github_page(url):
    return ('<html>\n<head>\n<meta http-equiv="refresh" content="0; url=%s" />\n</head>\n'
            '<body><a href="%s">%s</a></body>\n</html>\n' % (url, url, url))


def plan(settings, src):
    w = settings["biologic"]["website"]
    tabs = list(w["tabs"])
    repo = (settings.get("reproducibility") or {}).get("git_repo_url", "")
    if repo and repo != "ASK" and GITHUB_TAB not in tabs:
        tabs.append(GITHUB_TAB)                      # default: a repo exists -> GitHub tab
    rename = {}
    for p in sorted(src.glob("*.html")):
        if p.name in SKIP or p.name in tabs:
            continue
        rename[p.name] = p.with_suffix(".htm").name  # not a tab -> .htm
    # index.html is a redirect stub (not published): links to it point to the page it redirects to
    stub = src / "index.html"
    if stub.exists():
        m = re.search(r"url=['\"]?([^\"'>\s]+)", stub.read_text(errors="replace"), re.I)   # Quarto writes URL='x.html'
        tgt = m.group(1) if m else tabs[0]
        rename["./index.html"] = rename.get(tgt, tgt); rename["index.html"] = rename.get(tgt, tgt)
    return w, tabs, repo, rename


def publish(settings_path, src, dry_run=False):
    settings = json.load(open(settings_path)); src = Path(src)
    w, tabs, repo, rename = plan(settings, src)
    web = Path(w["web_folder"])
    log = {"web_folder": str(web), "tabs": tabs, "renamed": rename, "github": repo}
    if dry_run:
        print(json.dumps(log, indent=1)); return log
    marker = {}
    if web.exists() and any(web.iterdir()) and not (web / MARKER).exists():
        bak = web.with_name("html_bak_" + time.strftime("%Y%m%d%H%M"))
        web.rename(bak); log["backup"] = str(bak)
    elif (web / MARKER).exists():
        log["updated_in_place"] = True
        marker = json.load(open(web / MARKER))
    web.mkdir(parents=True, exist_ok=True)
    # per-source manifests; an old single-source marker owns every file already in the folder
    sources = marker.get("sources") or ({marker["src"]: [str(q.relative_to(web)) for q in web.rglob("*") if q.is_file() and q.name != MARKER]}
                                        if marker.get("src") else {})
    mine = []
    for q in src.rglob("*"):
        if not q.is_file() or q.name in SKIP or set(q.relative_to(src).parts) & SKIP_DIRS:
            continue
        rel = q.relative_to(src)
        if len(rel.parts) == 1:
            nm = rename.get(q.name, q.name)
            if q.suffix == ".html" and nm.endswith(".html") and q.name not in tabs:
                continue
            rel = Path(nm)
        mine.append(str(rel))
    foreign = {f: o for o, fl in sources.items() if o != str(src) for f in fl}
    clash = sorted(f for f in mine if f in foreign and f != GITHUB_TAB)
    if clash:
        sys.exit("refused: these files of %s would overwrite files of another published book: %s" % (src, clash[:20]))
    sources[str(src)] = mine
    log["sources"] = {k: len(v) for k, v in sources.items()}
    keys = sorted(rename, key=len, reverse=True)       # "./index.html" before "index.html"
    pat = re.compile('(?<=["\'/])(' + "|".join(re.escape(k.lstrip("./")) for k in keys) + ')(?=["\'#?])') if rename else None
    flat = {k.lstrip("./"): v for k, v in rename.items()}
    # books link each other as ../<sibling book>/<page> in html_local/; the web folder is flat, so the prefix goes
    sib = sorted(d.name for d in src.parent.iterdir() if d.is_dir() and d != src)
    sibpat = re.compile(r"(?<=[\"'])\.\./(" + "|".join(re.escape(s) for s in sib) + r")/") if sib else None
    for p in src.iterdir():
        if p.name in SKIP or p.name in SKIP_DIRS:
            continue
        if p.is_dir():
            shutil.copytree(p, web / p.name, dirs_exist_ok=True); continue
        name = rename.get(p.name, p.name)
        if p.suffix == ".html" and name.endswith(".html") and p.name not in tabs:
            continue
        if p.suffix in (".html", ".htm") and pat:
            t = p.read_text(errors="replace")
            if sibpat: t = sibpat.sub("", t)
            (web / name).write_text(pat.sub(lambda m: flat[m.group(0)], t))
        else:
            shutil.copy2(p, web / name)
    if repo and GITHUB_TAB in tabs:
        (web / GITHUB_TAB).write_text(github_page(repo))
    (web / MARKER).write_text(json.dumps({"date": time.strftime("%Y-%m-%dT%H:%M:%S"), "src": str(src), "sources": sources}))
    for root, dirs, files in os.walk(web):
        os.chmod(root, 0o2775)
        for f in files:
            os.chmod(os.path.join(root, f), 0o664)
    log["verify"] = verify(web, tabs)
    json.dump(log, open(Path(settings_path).parent.parent.parent.parent / "workdir" / "02_biologic_website" / "web_deploy.json", "w"), indent=1)
    print(json.dumps(log, indent=1))
    return log


def verify(web, tabs):
    web = Path(web)
    top_html = sorted(p.name for p in web.glob("*.html"))
    nested_html = [str(p.relative_to(web)) for p in web.rglob("*.html") if p.parent != web]
    broken, warnings = [], []
    for p in list(web.glob("*.htm")) + list(web.glob("*.html")):
        t = re.sub(r"<script\b.*?</script>", "", p.read_text(errors="replace"), flags=re.S | re.I)
        for h in re.findall(r'<(?:a|img|link|iframe|source|embed)\b[^>]*?\b(?:href|src)="([^"#?]+)', t):
            if re.match(r"^(https?:|mailto:|data:|javascript:|//)", h):
                continue
            if re.match(r"^[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)+/", h) and not (web / h).exists():
                warnings.append(f"{p.name} -> {h} (external link without scheme)"); continue
            if not (web / h).exists():
                broken.append(f"{p.name} -> {h}")
    return {"top_level_html": top_html, "tabs_ok": top_html == sorted(tabs),
            "nested_html": nested_html, "broken_relative_links": broken[:50], "n_broken": len(broken), "warnings": warnings[:20]}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--settings", required=True); ap.add_argument("--src", required=True)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    r = publish(a.settings, a.src, a.dry_run)
    sys.exit(0 if a.dry_run or (r["verify"]["tabs_ok"] and not r["verify"]["n_broken"] and not r["verify"]["nested_html"]) else 1)

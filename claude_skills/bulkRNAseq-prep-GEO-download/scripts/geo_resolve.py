#!/usr/bin/env python3
"""Resolve a GEO accession to its sequencing runs and write a FASTQ manifest.

GSE -> GSM (GEO family SOFT) -> SRX (Sample_relation) -> SRR + FASTQ URLs/MD5/bytes (ENA portal filereport).

Standard library only (urllib, csv, gzip), Python >= 3.6, so it runs in a sandbox, on a laptop or on a
compute node alike. It only fetches metadata (a few hundred kB).

Accessions accepted:
  GSExxxx   - a Series. A SuperSeries is detected; its SubSeries are listed and the script stops
              (exit 3) unless --subseries picks one or --allow-superseries takes all samples.
  GSMxxxx   - one or more samples (repeat the argument or comma-separate).
  SRP/ERP/PRJNA/PRJEB/SRX/SRR - passed straight to the ENA filereport (no GEO titles; ENA sample_title is used).

One manifest row per FILE: an SE run gives one row (mate SE), a PE run two rows (mate R1/R2).
Exit codes: 0 ok, 2 usage/network/disk error, 3 SuperSeries needs a choice,
            4 samples without any run on ENA (manifest still written, rows flagged source=MISSING).
"""
import argparse
import csv
import gzip
import io
import re
import os
import shutil
import ssl
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/soft/{gse}_family.soft.gz"
ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_SEARCH = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_FIELDS = ["run_accession", "experiment_accession", "sample_accession", "sample_alias", "sample_title",
              "library_layout", "read_count", "base_count", "fastq_ftp", "fastq_md5", "fastq_bytes"]

MANIFEST_COLS = ["sample_id", "gsm", "title", "srx", "srr", "runs_in_sample", "layout", "mate",
                 "read_count", "base_count", "read_length", "url", "md5", "bytes", "target_file",
                 "link_name", "source"]


def ssl_context():
    """Use an explicit CA bundle when one is configured or the system has one.

    A conda python ships its own CA store; behind TLS-inspecting proxies (sandboxes, some institute
    networks) only the system bundle verifies, which is why curl works while urllib fails with
    CERTIFICATE_VERIFY_FAILED. Order: $SSL_CERT_FILE, $REQUESTS_CA_BUNDLE, $CURL_CA_BUNDLE, system paths.
    """
    cands = [os.environ.get(k) for k in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE")]
    cands += ["/etc/ssl/certs/ca-certificates.crt", "/etc/pki/tls/certs/ca-bundle.crt"]
    for c in cands:
        if c and os.path.isfile(c):
            return ssl.create_default_context(cafile=c)
    return ssl.create_default_context()


SSL_CTX = ssl_context()


def log(msg):
    sys.stderr.write(msg + "\n")
    sys.stderr.flush()


class HTTPNotFound(Exception):
    pass


def _curl_get(url, timeout):
    """curl transport: used by default when curl is on PATH (see GEO_HTTP below)."""
    p = subprocess.run(["curl", "-sS", "-L", "--fail", "--max-time", str(timeout), "--retry", "3",
                        "--retry-delay", "5", url], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode == 22 and (b" 404" in p.stderr or b" 400" in p.stderr):
        raise HTTPNotFound(url)
    if p.returncode != 0:
        raise OSError("curl rc=%d %s" % (p.returncode, p.stderr.decode("utf-8", "replace").strip()))
    return p.stdout


def _urllib_get(url, timeout):
    try:
        with urllib.request.urlopen(url, timeout=timeout, context=SSL_CTX) as r:
            return r.read()
    except urllib.error.HTTPError as e:
        if e.code in (400, 404):
            raise HTTPNotFound(url)
        raise


def http_get(url, params=None, retries=3, timeout=90):
    """GET with retries. Transport from $GEO_HTTP: 'curl', 'urllib' or 'auto' (default: curl if on PATH).

    Why curl first: a conda/pyenv python may bundle an OpenSSL whose TLS ClientHello some middleboxes
    drop (handshake timeout to ftp.ncbi.nlm.nih.gov while curl and the system python succeed).
    """
    if params:
        url = url + "?" + urllib.parse.urlencode(params)
    mode = os.environ.get("GEO_HTTP", "auto")
    use_curl = mode == "curl" or (mode == "auto" and shutil.which("curl"))
    last = None
    for attempt in range(1, retries + 1):
        try:
            return _curl_get(url, timeout) if use_curl else _urllib_get(url, timeout)
        except HTTPNotFound:
            raise
        except (urllib.error.URLError, OSError) as e:
            last = e
            if "CERTIFICATE_VERIFY_FAILED" in str(e):
                raise RuntimeError("TLS verification failed for %s - set SSL_CERT_FILE to the system CA bundle" % url)
        log("  retry %d/%d %s (%s)" % (attempt, retries, url.split("?")[0], last))
        time.sleep(5 * attempt)
    raise RuntimeError("GET failed after %d attempts: %s (%s)" % (retries, url, last))


def gse_stub(gse):
    num = gse[3:]
    return "GSE" + (num[:-3] if len(num) > 3 else "") + "nnn"


def parse_family_soft(text):
    """Return (series, samples) from GEO family SOFT text."""
    series = {"relations": [], "title": "", "accession": ""}
    samples, cur, section = [], None, None
    for line in text.splitlines():
        if line.startswith("^SERIES"):
            section = "series"
            series["accession"] = line.split("=", 1)[1].strip()
        elif line.startswith("^SAMPLE"):
            section = "sample"
            cur = {"gsm": line.split("=", 1)[1].strip(), "title": "", "srx": []}
            samples.append(cur)
        elif line.startswith("^"):
            section = None
        elif section == "series" and line.startswith("!Series_relation"):
            series["relations"].append(line.split("=", 1)[1].strip())
        elif section == "series" and line.startswith("!Series_title"):
            series["title"] = line.split("=", 1)[1].strip()
        elif section == "sample" and line.startswith("!Sample_title"):
            cur["title"] = line.split("=", 1)[1].strip()
        elif section == "sample" and line.startswith("!Sample_relation") and "SRA:" in line:
            m = re.search(r"((?:SRX|ERX|DRX)\d+)", line)
            if m:
                cur["srx"].append(m.group(1))
    return series, samples


def fetch_soft(gse):
    raw = http_get(GEO_FTP.format(stub=gse_stub(gse), gse=gse))
    return gzip.GzipFile(fileobj=io.BytesIO(raw)).read().decode("utf-8", "replace")


def _tsv(data):
    txt = data.decode("utf-8")
    return list(csv.DictReader(io.StringIO(txt), delimiter="\t")) if txt.strip() else []


def ena_filereport(accession):
    try:
        return _tsv(http_get(ENA_FILEREPORT, {"accession": accession, "result": "read_run",
                                              "fields": ",".join(ENA_FIELDS), "format": "tsv"}))
    except HTTPNotFound:  # not (yet) known to ENA
        return []


def ena_runs_for_gsm(gsm):
    try:
        return _tsv(http_get(ENA_SEARCH, {"result": "read_run", "query": 'sample_alias="%s"' % gsm,
                                          "fields": ",".join(ENA_FIELDS), "format": "tsv"}))
    except HTTPNotFound:
        return []


def safe_name(s):
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", s.strip())
    return s.strip("_") or "sample"


def load_map(path):
    """Two-column TSV key<TAB>sample_id; key = GSM or GEO title; lines starting with # ignored."""
    out = {}
    with open(path) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) >= 2 and row[0] and not row[0].startswith("#"):
                out[row[0].strip()] = row[1].strip()
    return out


def _row(s, sid, srx, srr, n_runs, layout, mate, rc, bc, rl, url, md5, size, target, link, source):
    return {"sample_id": sid, "gsm": s["gsm"], "title": s["title"], "srx": srx, "srr": srr,
            "runs_in_sample": n_runs, "layout": layout, "mate": mate, "read_count": rc, "base_count": bc,
            "read_length": rl, "url": url, "md5": md5, "bytes": size, "target_file": target,
            "link_name": link, "source": source}


def build_rows(samples, ena_by_srx, ena_by_gsm, sample_map, url_scheme):
    rows, missing = [], []
    for s in samples:
        runs = []
        for srx in s["srx"]:
            runs.extend(ena_by_srx.get(srx, []))
        if not runs:
            runs = ena_by_gsm.get(s["gsm"], [])
        runs = sorted({r["run_accession"]: r for r in runs}.values(), key=lambda r: r["run_accession"])
        sid = next((sample_map[k] for k in (s["gsm"], s["title"]) if k in sample_map), None)
        sid = safe_name(sid or s["title"] or s["gsm"])
        if not runs:
            missing.append(s["gsm"])
            rows.append(_row(s, sid, ";".join(s["srx"]), "", 0, "", "", "", "", "", "", "", "", "", "", "MISSING"))
            continue
        n_runs = len(runs)
        for r in runs:
            srr = r["run_accession"]
            layout = (r.get("library_layout") or "").upper()
            urls = [u for u in (r.get("fastq_ftp") or "").split(";") if u]
            md5s = (r.get("fastq_md5") or "").split(";")
            sizes = (r.get("fastq_bytes") or "").split(";")
            rc, bc = r.get("read_count") or "", r.get("base_count") or ""
            try:
                rl = int(round(int(bc) / int(rc) / (2 if layout == "PAIRED" else 1)))
            except (ValueError, ZeroDivisionError):
                rl = ""
            suffix = "" if n_runs == 1 else "_" + srr
            if not urls:  # run is registered but ENA has no FASTQ yet -> SRA toolkit fallback
                for mate in (["R1", "R2"] if layout == "PAIRED" else ["SE"]):
                    tag = {"SE": "", "R1": "_1", "R2": "_2"}[mate]
                    ltag = "" if mate == "SE" else "_" + mate
                    rows.append(_row(s, sid, r["experiment_accession"], srr, n_runs, layout, mate, rc, bc, rl,
                                     "", "", "", "%s%s.fastq.gz" % (srr, tag),
                                     "%s%s%s.fastq.gz" % (sid, suffix, ltag), "SRA"))
                continue
            trip = list(zip(urls, md5s, sizes))
            if layout == "PAIRED":  # ENA may add an orphan-read file SRRxxx.fastq.gz next to _1/_2: keep mates only
                mates_only = [t for t in trip if re.search(r"_[12]\.fastq\.gz$", t[0])]
                trip = mates_only or trip
            for u, m, b in trip:
                fname = u.rsplit("/", 1)[1]
                mm = re.search(r"_([12])\.fastq\.gz$", fname)
                mate = ("R" + mm.group(1)) if (mm and layout == "PAIRED") else "SE"
                ltag = "" if mate == "SE" else "_" + mate
                full = u if re.match(r"^[a-z]+://", u) else url_scheme + "://" + u
                rows.append(_row(s, sid, r["experiment_accession"], srr, n_runs, layout, mate, rc, bc, rl,
                                 full, m, b, fname, "%s%s%s.fastq.gz" % (sid, suffix, ltag), "ENA"))
    return rows, missing


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("accession", nargs="+", help="GSE, GSM(s), or an SRA/ENA project/experiment/run accession")
    ap.add_argument("--out", required=True, help="manifest TSV to write")
    ap.add_argument("--subseries", help="for a SuperSeries: the SubSeries GSE to use")
    ap.add_argument("--allow-superseries", action="store_true", help="take all samples of a SuperSeries")
    ap.add_argument("--sample-map", help="TSV key<TAB>sample_id (key = GSM or GEO title); default sample_id = GEO title")
    ap.add_argument("--url-scheme", default="https", choices=["https", "ftp"],
                    help="ENA returns scheme-less paths; default https")
    ap.add_argument("--dest-dir", help="check free space here against the manifest total x1.2")
    a = ap.parse_args()

    accs = [x.strip().upper() for arg in a.accession for x in arg.split(",") if x.strip()]
    samples, series_rel = [], []
    if len(accs) == 1 and accs[0].startswith("GSE"):
        gse = accs[0]
        series, samples = parse_family_soft(fetch_soft(gse))
        subs = [r.split(":", 1)[1].strip() for r in series["relations"] if r.startswith("SuperSeries of")]
        log("%s: %s" % (gse, series["title"]))
        if subs:
            log("%s is a SuperSeries with %d SubSeries:" % (gse, len(subs)))
            for sub in subs:
                try:
                    sser, ssam = parse_family_soft(fetch_soft(sub))
                    log("  %s  n=%d  %s" % (sub, len(ssam), sser["title"]))
                except Exception as e:  # listing is informative only
                    log("  %s  (could not read: %s)" % (sub, e))
            if a.subseries:
                if a.subseries.upper() not in subs:
                    log("ERROR: --subseries %s is not a SubSeries of %s" % (a.subseries, gse))
                    return 2
                series, samples = parse_family_soft(fetch_soft(a.subseries.upper()))
            elif not a.allow_superseries:
                log("Ask which SubSeries: rerun with --subseries GSE..., or --allow-superseries for all. Nothing written.")
                return 3
        series_rel = series["relations"]
        parent = [r for r in series["relations"] if r.startswith("SubSeries of")]
        if parent:
            log("note: this series is a %s" % parent[0])
    elif all(x.startswith("GSM") for x in accs):
        samples = [{"gsm": g, "title": "", "srx": []} for g in accs]
    else:  # SRP / PRJ / SRX / SRR: group runs by ENA sample_alias
        recs = []
        for acc in accs:
            recs.extend(ena_filereport(acc))
        by_alias = {}
        for r in recs:
            by_alias.setdefault(r["sample_alias"] or r["sample_accession"], []).append(r)
        for alias, rs in sorted(by_alias.items()):
            samples.append({"gsm": alias, "title": rs[0].get("sample_title") or alias,
                            "srx": sorted({x["experiment_accession"] for x in rs})})

    log("samples: %d" % len(samples))
    ena_by_srx, ena_by_gsm = {}, {}
    # one bulk query per study (SRP / BioProject named in the series) instead of one call per SRX:
    # far faster, and the ENA portal answers bursts of per-experiment calls with HTTP 500.
    studies = []
    for rel in series_rel:
        m = re.search(r"((?:SRP|ERP|DRP)\d+|PRJ[A-Z]{2}\d+)", rel)
        if m and m.group(1) not in studies:
            studies.append(m.group(1))
    wanted = {x for s in samples for x in s["srx"]}
    for study in studies:
        if wanted and wanted.issubset(ena_by_srx):
            break
        recs = ena_filereport(study)
        log("ENA filereport %s: %d runs" % (study, len(recs)))
        for r in recs:
            if r["experiment_accession"] in wanted:
                ena_by_srx.setdefault(r["experiment_accession"], []).append(r)
    for s in samples:
        for srx in s["srx"]:
            if srx not in ena_by_srx:
                ena_by_srx[srx] = ena_filereport(srx)
                time.sleep(1.0)
        if not any(ena_by_srx.get(x) for x in s["srx"]):
            ena_by_gsm[s["gsm"]] = ena_runs_for_gsm(s["gsm"])
            if ena_by_gsm[s["gsm"]] and not s["title"]:
                s["title"] = ena_by_gsm[s["gsm"]][0].get("sample_title", "")
    sample_map = load_map(a.sample_map) if a.sample_map else {}
    rows, missing = build_rows(samples, ena_by_srx, ena_by_gsm, sample_map, a.url_scheme)

    seen = {}
    for r in rows:
        if r["link_name"]:
            seen[r["link_name"]] = seen.get(r["link_name"], 0) + 1
    clashes = [k for k, v in seen.items() if v > 1]
    if clashes:
        log("ERROR: link names collide (sample ids not unique), use --sample-map: %s" % ", ".join(clashes[:5]))
        return 2

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=MANIFEST_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    runs = sorted({r["srr"] for r in rows if r["srr"]})
    total = sum(int(r["bytes"]) for r in rows if r["bytes"])
    multi = sorted({r["gsm"] for r in rows if str(r["runs_in_sample"]) not in ("0", "1")})
    layouts = sorted({r["layout"] for r in rows if r["layout"]})
    lens = sorted({str(r["read_length"]) for r in rows if r["read_length"] != ""})
    log("manifest: %s  files=%d runs=%d layout=%s read_length=%s total=%.2f GB"
        % (a.out, len(rows), len(runs), ",".join(layouts), ",".join(lens), total / 1e9))
    if multi:
        log("NOTE: %d samples have >1 run; links carry the SRR; concatenate only on request: %s"
            % (len(multi), ", ".join(multi[:10])))
    sra = sorted({r["srr"] for r in rows if r["source"] == "SRA"})
    if sra:
        log("NOTE: %d runs have no FASTQ on ENA (yet) -> SRA toolkit fallback: %s" % (len(sra), ", ".join(sra[:10])))
    rc = 0
    if a.dest_dir:
        free = shutil.disk_usage(a.dest_dir).free
        log("disk: need %.1f GB (x1.2 = %.1f GB), free %.1f GB at %s"
            % (total / 1e9, 1.2 * total / 1e9, free / 1e9, a.dest_dir))
        if free < 1.2 * total:
            log("ERROR: not enough free space at %s" % a.dest_dir)
            rc = 2
    if missing:
        log("WARNING: no runs found on ENA for: %s" % ", ".join(missing))
        rc = rc or 4
    return rc


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""geo_ena_lib.py - stdlib helpers for skill bulkRNAseq-prep-create-design-file-from-GEO.

  fetch_family_soft(gse, cache_dir)  -> (path of <GSE>_family.soft.gz, url); downloaded once, then cached
  parse_family_soft(path)            -> dict(series=..., platforms=..., samples=[...]) in SOFT (= GEO) order
  subseries_of(series)               -> SubSeries accessions when the series is a SuperSeries
  fetch_ena_filereport(acc, cache)   -> (list of dict rows, one per run; url) from the ENA portal API
  clean_label(text, prefix)          -> R-safe CamelCase label that never starts with a digit

Nothing here decides anything about the design; it only reads public records faithfully.
"""
import csv
import gzip
import io
import os
import re
import shutil
import subprocess
import urllib.request
from collections import OrderedDict

GEO_SOFT_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/soft/{gse}_family.soft.gz"
ENA_FILEREPORT = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run"
                  "&fields={fields}&format=tsv")
ENA_FIELDS = ["run_accession", "sample_accession", "secondary_sample_accession", "experiment_accession",
              "study_accession", "secondary_study_accession", "sample_alias", "sample_title",
              "experiment_title", "library_layout", "library_strategy", "library_source",
              "instrument_model", "read_count", "base_count", "fastq_ftp", "fastq_md5", "fastq_bytes"]


def _download(url, dest):
    """curl first (some hosts' Python TLS stack times out on NCBI/EBI where curl works), urllib as fallback."""
    tmp = dest + ".part"
    if shutil.which("curl"):
        r = subprocess.run(["curl", "-fsSL", "--retry", "3", "--max-time", "300", "-o", tmp, url])
        if r.returncode == 0:
            os.replace(tmp, dest)
            return dest
    with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as fh:
        fh.write(r.read())
    os.replace(tmp, dest)
    return dest


def soft_url(gse):
    return GEO_SOFT_URL.format(stub=gse[:-3] + "nnn", gse=gse)


def fetch_family_soft(gse, cache_dir):
    """Download <GSE>_family.soft.gz into cache_dir (kept; re-used on the next call)."""
    os.makedirs(cache_dir, exist_ok=True)
    dest = os.path.join(cache_dir, "%s_family.soft.gz" % gse)
    if not os.path.exists(dest):
        _download(soft_url(gse), dest)
    return dest, soft_url(gse)


def _open_text(path):
    if path.endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def parse_family_soft(path):
    """Parse a GEO family SOFT file.

    Every '!<Entity>_<field> = value' line is kept; repeated fields become lists. Sample characteristics
    ('key: value') are split into an ordered dict. Sample order = order of ^SAMPLE blocks = GEO order.
    """
    series, platforms, samples = OrderedDict(), OrderedDict(), []
    cur, kind = None, None
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("^"):
                ent, _, acc = line[1:].partition(" = ")
                kind = ent.strip().upper()
                if kind == "SERIES":
                    cur = series
                    cur["accession"] = acc.strip()
                elif kind == "PLATFORM":
                    cur = OrderedDict(accession=acc.strip())
                    platforms[acc.strip()] = cur
                elif kind == "SAMPLE":
                    cur = OrderedDict(accession=acc.strip(), characteristics=OrderedDict())
                    samples.append(cur)
                else:
                    cur = None
                continue
            if cur is None or not line.startswith("!") or " = " not in line:
                continue
            key, _, val = line[1:].partition(" = ")
            key = re.sub(r"^(Series|Platform|Sample)_", "", key)
            val = val.strip()
            if kind == "SAMPLE" and key.startswith("characteristics_ch"):
                k, sep, v = val.partition(": ")
                if not sep:
                    k, v = "characteristic_%d" % (len(cur["characteristics"]) + 1), val
                cur["characteristics"][k.strip()] = v.strip()
                continue
            if key in cur:
                if not isinstance(cur[key], list):
                    cur[key] = [cur[key]]
                cur[key].append(val)
            else:
                cur[key] = val
    return {"series": series, "platforms": platforms, "samples": samples}


def as_list(v):
    if v is None:
        return []
    return v if isinstance(v, list) else [v]


def first(v):
    v = as_list(v)
    return v[0] if v else ""


def subseries_of(series):
    return [re.sub(r"^SuperSeries of:\s*", "", r) for r in as_list(series.get("relation"))
            if r.startswith("SuperSeries of")]


def relation_ids(series):
    """BioProject / SRA study / SuperSeries accessions from the Series_relation lines."""
    out = OrderedDict()
    for r in as_list(series.get("relation")):
        m = re.search(r"bioproject/(PRJ[A-Z]+\d+)", r)
        if m:
            out["bioproject"] = m.group(1)
        m = re.search(r"term=([SED]RP\d+)", r)
        if m:
            out["sra_study"] = m.group(1)
        m = re.match(r"SubSeries of:\s*(GSE\d+)", r)
        if m:
            out.setdefault("superseries", []).append(m.group(1))
    return out


def sample_relation(sample, tag):
    """Accession from a Sample_relation line, e.g. tag 'SRA' -> SRX..., tag 'BioSample' -> SAMN..."""
    for r in as_list(sample.get("relation")):
        if r.startswith(tag):
            m = re.search(r"([SED]RX\d+|SAM[NED]A?\d+)", r)
            if m:
                return m.group(1)
    return ""


def processing_facts(samples):
    """Genome build / Ensembl release / tool versions as stated in Sample_data_processing (verbatim-derived)."""
    text = " ".join(" ".join(as_list(s.get("data_processing"))) for s in samples)
    facts = OrderedDict()
    m = re.search(r"Genome_build:\s*([^\s;,]+)", text, re.I)
    facts["genome_build"] = m.group(1) if m else ""
    m = re.search(r"release[-_ ]?(\d+)", text, re.I)
    facts["ensembl_release"] = m.group(1) if m else ""
    for tool in ["STAR", "RSEM", "DESeq2", "HISAT2", "salmon", "kallisto", "featureCounts", "R"]:
        m = (re.search(r"\b%s\b[^()]{0,40}\(version ([\d.]+)\)" % re.escape(tool), text)
             or re.search(r"\b%s\b\s+v?(\d+\.\d+(?:\.\d+)?)" % re.escape(tool), text))
        if m:
            facts[tool] = m.group(1)
    return facts


def fetch_ena_filereport(accession, cache_dir):
    os.makedirs(cache_dir, exist_ok=True)
    dest = os.path.join(cache_dir, "%s.ena_filereport.tsv" % accession)
    url = ENA_FILEREPORT.format(acc=accession, fields=",".join(ENA_FIELDS))
    if not os.path.exists(dest):
        _download(url, dest)
    with open(dest, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t")), url


def clean_label(text, prefix="X"):
    """'non-neuronal' -> 'NonNeuronal', 'small intestine (SI)' -> 'SmallIntestineSI', '7 days' -> '<prefix>7Days'.

    Words already containing capitals are kept as written (SI, C57BL); others are capitalised. The result
    is alphanumeric only and never starts with a digit (R make.names / DESeq2 level safe).
    """
    words = re.split(r"[^A-Za-z0-9]+", str(text).strip())
    out = "".join(w if re.search(r"[A-Z]", w) else w[:1].upper() + w[1:] for w in words if w)
    if not out:
        return ""
    if out[0].isdigit():
        out = (prefix or "X") + out
    return out


def safe_name(text, prefix="X"):
    """Minimal cleaning for sample.id / sample.group style names: case and underscores are kept, any other
    non-alphanumeric run becomes '_', and only a leading digit gets a prefix ('Bern_ColNeg_1' unchanged,
    'WT 1' -> 'WT_1', '2wk_ko_1' -> 'X2wk_ko_1')."""
    out = re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9_]+", "_", str(text).strip())).strip("_")
    if out and out[0].isdigit():
        out = (prefix or "X") + out
    return out

#!/usr/bin/env python3
"""create_analysis_settings.py - write the analysis settings record of a bulk RNA-seq project
(skill bulkRNAseq-main-define-analysis-settings).

    python create_analysis_settings.py --project-id <ID> \
        --metadata <repo>/design/<ID>.metadata.json \
        --model    <repo>/design/model.table.txt \
        --input-data <repo>/design/<ID>.input_data.yaml \
        --results-dir <nf-core results folder> \
        --answers  <repo>/design/<ID>.settings.answers.json \
        --outdir   <repo>/design

Settings the pipeline already knows (strandedness, read length, paired end, quantification level, the counts
and TPM files, species and annotation release, the comparison names) are read from the records and from the
pipeline output. Everything else comes from the answers file. Nothing is guessed: a value that is neither
readable nor answered is written ASK.
"""
import argparse
import csv
import glob
import json
import os
import re
import hashlib
import subprocess
from collections import Counter, OrderedDict
from pathlib import Path

ASK = "ASK"

# house defaults: only values that are a convention, never a scientific choice
DEFAULTS = {
    "exploratory": {"n_top_variable_genes": 1000},
    "display": {"count_table_headline": "TPM-values for all Samples",
                "count_table_sidelabel": "TPM",
                "heatmap_headline": "Heatmap: Row-averaged Expr"},
    # internal DB connection details never go into the record (it is tracked in git): placeholder + the
    # project-relative path of the untracked local config resolved by bl_connection() (website module)
    "biologic": {"db_user": "LOCAL_CONFIG", "db_host": "LOCAL_CONFIG", "db_port": "LOCAL_CONFIG",
                 "local_config": "envs/local_connections/biologic_db.local.json"},
    "analysis_scope": {"calculate_DGE": True, "calculate_LRT": True,
                       "external_dge_results": "none", "external_lrt_results": "none",
                       "external_pca": "none"},
    "timecourse": {"design_column": "none", "units": "none"},
}


def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return [{k.strip('"'): (v or "").strip().strip('"') for k, v in row.items()}
                for row in csv.DictReader(fh, delimiter="\t")]


def read_simple_yaml(path):
    """minimal reader for the input-data record written by bulkRNAseq-main-locate-input-data (2-space nesting)."""
    root, stack = {}, [(-1, {})]
    stack = [(-1, root)]
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.lstrip().startswith(("#", "- ")):
            continue
        indent = len(line) - len(line.lstrip())
        key, _, value = line.strip().partition(":")
        while stack and indent <= stack[-1][0]:
            stack.pop()
        parent = stack[-1][1]
        value = value.strip().strip('"')
        if value == "":
            parent[key] = {}
            stack.append((indent, parent[key]))
        else:
            parent[key] = value
    return root


def strandedness_from_results(results_dir):
    """the pipeline's own strand check -> (value, note). Unanimous across samples, or ASK."""
    if not results_dir:
        return ASK, "no results folder given"
    calls = []
    for sheet in glob.glob(os.path.join(results_dir, "samplesheets", "*.csv")):
        for row in csv.DictReader(open(sheet)):
            v = (row.get("strandedness") or "").strip()
            if v and v != "auto":
                calls.append(v)
    if not calls:
        for summary in glob.glob(os.path.join(results_dir, "multiqc", "*", "*_data",
                                              "multiqc_strand_check_summary_table.txt")):
            for row in csv.DictReader(open(summary), delimiter="\t"):
                v = (row.get("salmon_inferred") or row.get("rseqc_inferred") or "").strip()
                if v:
                    calls.append(v)
    if not calls:
        return ASK, "no strand check found in the results folder"
    counts = Counter(calls)
    if len(counts) == 1:
        return calls[0], "inferred by the pipeline's strand check, unanimous across %d samples" % len(calls)
    return ASK, "strand check disagrees between samples: %s - ask the analyst" % dict(counts)


def read_length_from_results(results_dir):
    """median raw read length from the MultiQC general statistics table."""
    if not results_dir:
        return ASK, "no results folder given"
    for stats in glob.glob(os.path.join(results_dir, "multiqc", "*", "*_data", "multiqc_general_stats.txt")):
        rows = list(csv.DictReader(open(stats), delimiter="\t"))
        col = next((c for c in (rows[0] if rows else {})
                    if "median_sequence_length" in c and "trimmed" not in c), None)
        if not col:
            continue
        vals = [float(r[col]) for r in rows if r.get(col)]
        if vals:
            common = Counter(int(round(v)) for v in vals).most_common(1)[0][0]
            return "%dbp" % common, "median raw read length over %d FastQC reports" % len(vals)
    return ASK, "no MultiQC general statistics table found"


# ---- reproducibility: the container image and the code repository ------------------------------
CRICK_IMAGE = "/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif"
DOCKER_REPO = "boeings/r450.python310.ubuntu.22.04"
DOCKER_TAG = "2026.11"
DEF_URL = ("https://github.com/decusInLabore/singularityInstance/blob/main/definition_files/"
           "r450.python310.ubuntu.22.04.def")


def sha256_file(path):
    """sha256 of the .sif (4-5 GB; about 20 s on nemo). ASK if the image is not readable."""
    if not path or not os.access(path, os.R_OK):
        return ASK
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def _curl_json(url, headers=()):
    """curl rather than urllib: urllib fails certificate verification on some Crick hosts."""
    cmd = ["curl", "-fsSL", "-m", "30"]
    for hd in headers:
        cmd += ["-H", hd]
    try:
        return json.loads(subprocess.run(cmd + [url], capture_output=True, text=True, check=True).stdout)
    except Exception:
        return None


def docker_tag_info(repo, tag):
    """digest of <repo>:<tag> on Docker Hub plus the .sif sha256 the image was built from (label
    uk.ac.crick.babs.sif.sha256), read from the image config without pulling any layer."""
    info = {"digest": ASK, "label_sif_sha256": ASK}
    t = _curl_json("https://hub.docker.com/v2/repositories/%s/tags/%s" % (repo, tag))
    if t and t.get("digest"):
        info["digest"] = t["digest"]
    tok = _curl_json("https://auth.docker.io/token?service=registry.docker.io&scope=repository:%s:pull" % repo)
    if tok and tok.get("token"):
        auth = "Authorization: Bearer " + tok["token"]
        m = _curl_json("https://registry-1.docker.io/v2/%s/manifests/%s" % (repo, tag),
                       [auth, "Accept: application/vnd.docker.distribution.manifest.v2+json,"
                              "application/vnd.oci.image.manifest.v1+json"])
        if m and m.get("config"):
            c = _curl_json("https://registry-1.docker.io/v2/%s/blobs/%s" % (repo, m["config"]["digest"]), [auth])
            lab = ((c or {}).get("config") or {}).get("Labels") or {}
            info["label_sif_sha256"] = lab.get("uk.ac.crick.babs.sif.sha256", ASK)
    return info


def git_repo_url(repo_dir):
    """https URL of the 'origin' remote of the project repository (ASK if there is none)."""
    try:
        u = subprocess.run(["git", "-C", repo_dir, "remote", "get-url", "origin"],
                           capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return ASK
    u = re.sub(r"^git@([^:]+):", r"https://\1/", u)
    return re.sub(r"\.git$", "", u) or ASK


def reproducibility_block(image, docker_repo, docker_tag, repo_dir, hash_image=True):
    sif = sha256_file(image) if hash_image else ASK
    dk = docker_tag_info(docker_repo, docker_tag)
    if ASK in (sif, dk["label_sif_sha256"]):
        match = ASK
    else:
        match = sif == dk["label_sif_sha256"]
    return OrderedDict([
        ("container_engine", "apptainer/singularity"),
        ("container_name", os.path.basename(image).rsplit(".sif", 1)[0] if image else ASK),
        ("container_crick_path", image or ASK),
        ("container_sif_sha256", sif),
        ("docker_hub_uri", "docker://%s" % docker_repo),
        ("docker_hub_tag", docker_tag),
        ("docker_hub_digest", dk["digest"]),
        ("docker_hub_url", "https://hub.docker.com/r/%s" % docker_repo),
        ("docker_label_sif_sha256", dk["label_sif_sha256"]),
        ("docker_matches_crick_image", match),
        ("definition_file_url", DEF_URL),
        ("git_repo_url", git_repo_url(repo_dir) if repo_dir else ASK),
    ])


def merge(base, extra):
    """recursive update: answers win over read values, read values win over defaults."""
    for k, v in (extra or {}).items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            merge(base[k], v)
        else:
            base[k] = v
    return base


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-id", required=True)
    ap.add_argument("--metadata", default="", help="<project_id>.metadata.json")
    ap.add_argument("--model", default="", help="model.table.txt")
    ap.add_argument("--input-data", default="", help="<project_id>.input_data.yaml")
    ap.add_argument("--results-dir", default="", help="nf-core results folder (strand check, read length)")
    ap.add_argument("--answers", default="", help="the analyst's answers, same shape as the record")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--container", default=CRICK_IMAGE, help="container image (.sif) the analysis runs in")
    ap.add_argument("--docker-repo", default=DOCKER_REPO, help="Docker Hub repository of the same image")
    ap.add_argument("--docker-tag", default=DOCKER_TAG, help="Docker Hub tag of the same image")
    ap.add_argument("--git-repo-dir", default="", help="project git repository (default: parent of --outdir)")
    ap.add_argument("--no-hash", action="store_true", help="skip the sha256 of the .sif")
    a = ap.parse_args()

    meta = json.loads(Path(a.metadata).read_text()) if a.metadata else {}
    proj = meta.get("project", {})
    model = read_tsv(a.model) if a.model else []
    inp = read_simple_yaml(a.input_data) if a.input_data else {}
    nf = inp.get("nfcore_rnaseq", {})

    strand, strand_note = strandedness_from_results(a.results_dir)
    length, length_note = read_length_from_results(a.results_dir)

    rec = OrderedDict()
    rec["project_id"] = a.project_id
    rec["record"] = "analysis settings (skill bulkRNAseq-main-define-analysis-settings); ASK = still to be answered"
    rec["project"] = OrderedDict([
        ("species", proj.get("species", ASK)),
        ("genome_build", proj.get("genome_build", ASK)),
        ("annotation_release", proj.get("release", ASK)),
        ("experiment_type", proj.get("experiment_type", ASK)),
    ])
    rec["library"] = OrderedDict([
        ("paired_end", proj.get("paired_end", ASK)),
        ("strandedness", strand),
        ("strandedness_note", strand_note),
        ("stranded", {"unstranded": False}.get(strand, True) if strand != ASK else ASK),
        ("read_length", length),
        ("read_length_note", length_note),
    ])
    rec["data"] = OrderedDict([
        ("quantification_level", inp.get("quantification_level", ASK)),
        ("counts_file", nf.get("counts_used", ASK)),
        ("tpm_file", nf.get("tpm_used", ASK)),
    ])
    rec["analysis_scope"] = OrderedDict([
        ("calculate_DGE", ASK), ("calculate_LRT", ASK),
        ("de_engine", ASK), ("model", ASK), ("covariates", ASK),
        ("comparisons", [r["comparisonID"] for r in model if r.get("type") == "DGE"] or ASK),
        ("lrt_models", [r["comparisonID"] for r in model if r.get("type") == "LRT"] or ASK),
        ("external_dge_results", ASK), ("external_lrt_results", ASK), ("external_pca", ASK),
    ])
    rec["thresholds"] = OrderedDict([
        ("padj", ASK), ("log2fc_for_tables", ASK), ("log2fc_for_highlighting", ASK),
    ])
    rec["exploratory"] = OrderedDict([("n_top_variable_genes", ASK), ("genes_of_interest", ASK)])
    rec["timecourse"] = OrderedDict([("design_column", ASK), ("units", ASK)])
    rec["display"] = OrderedDict([
        ("project_name", ASK), ("count_table_headline", ASK),
        ("count_table_sidelabel", ASK), ("heatmap_headline", ASK),
    ])
    rec["biologic"] = OrderedDict([
        ("viewer_requested", ASK), ("primDataDB", ASK), ("lab_categories_table", ASK),
        ("db_user", ASK), ("db_host", ASK), ("db_port", ASK), ("local_config", ASK),
    ])
    rec["reporting"] = OrderedDict([
        ("tissue", ASK), ("collection_details", ASK),
        ("manuscript_title", ASK), ("manuscript_abstract", ASK),
    ])
    rec["reproducibility"] = reproducibility_block(
        a.container, a.docker_repo, a.docker_tag,
        a.git_repo_dir or str(Path(a.outdir).resolve().parent), hash_image=not a.no_hash)

    merge(rec, DEFAULTS)                                           # house defaults over the ASK skeleton
    if a.answers:                                                  # the analyst wins over everything
        merge(rec, json.loads(Path(a.answers).read_text()))

    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    dest = out / ("%s.analysis.settings.json" % a.project_id)
    dest.write_text(json.dumps(rec, indent=2) + "\n")

    open_items = []

    def scan(obj, path=""):
        if isinstance(obj, dict):
            for k, v in obj.items():
                scan(v, "%s/%s" % (path, k))
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                scan(v, "%s[%d]" % (path, i))
        elif obj == ASK:
            open_items.append(path.lstrip("/"))

    scan(rec)
    print("written", dest)
    if open_items:
        print("still ASK (%d): %s" % (len(open_items), ", ".join(open_items)))
    else:
        print("no ASK values left")


if __name__ == "__main__":
    main()

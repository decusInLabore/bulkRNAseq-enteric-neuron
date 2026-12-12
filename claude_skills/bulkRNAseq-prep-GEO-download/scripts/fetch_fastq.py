#!/usr/bin/env python3
"""Download the FASTQ file(s) of ONE run from a geo_resolve.py manifest, with resume and MD5 verification.

Designed as the body of one Slurm array task (task i = i-th distinct run in manifest order), but runs
anywhere that is allowed to download (never on a login node).

Per file (SE: SRRx.fastq.gz; PE: SRRx_1/_2.fastq.gz - every mate has its own MD5):
  1. final file present + sidecar <file>.md5 matching the manifest MD5 + size matching -> skip (idempotent)
     final file present without sidecar -> hash it; keep if MD5 matches, else move aside and re-download
  2. download to <file>.part with resume (curl -C -, else wget -c), retries with back-off
  3. size check, then MD5 check against the manifest (= ENA fastq_md5); mismatch -> discard .part and
     start over (max --full-attempts); match -> rename to final name, write <file>.md5 (md5sum -c format)
  4. source=SRA rows (ENA has no FASTQ yet), or ENA failing with --sra-fallback: prefetch + fasterq-dump
     (SRA toolkit on PATH, or via $SRA_SIF with apptainer/singularity), gzip; no reference MD5 exists then,
     the observed MD5 is recorded with status SRA_NO_REF_MD5.
A status line per file is written to <outdir>/.status/<SRR>.tsv for the verification step.

Standard library only, Python >= 3.6. Exit 0 = all files of the run verified.
"""
import argparse
import csv
import glob
import hashlib
import os
import shutil
import subprocess
import sys
import time


def log(msg):
    sys.stderr.write("[%s] %s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg))
    sys.stderr.flush()


def read_manifest(path):
    with open(path) as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t")]


def run_list(rows):
    seen = []
    for r in rows:
        if r["srr"] and r["srr"] not in seen:
            seen.append(r["srr"])
    return seen


def md5sum(path, bs=8 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(bs), b""):
            h.update(chunk)
    return h.hexdigest()


def read_sidecar(path):
    try:
        with open(path + ".md5") as fh:
            return fh.read().split()[0].strip().lower()
    except (OSError, IndexError):
        return None


def write_sidecar(path, md5):
    tmp = path + ".md5.tmp"
    with open(tmp, "w") as fh:
        fh.write("%s  %s\n" % (md5, os.path.basename(path)))
    os.replace(tmp, path + ".md5")


def transfer(url, part, retries, timeout_idle):
    """Resumable transfer into `part`. Returns True when the tool exits cleanly."""
    if shutil.which("curl"):
        cmd = ["curl", "-sS", "-L", "--fail", "-C", "-", "--retry", str(retries), "--retry-delay", "30",
               "--retry-connrefused", "--connect-timeout", "60", "--speed-limit", "1024",
               "--speed-time", str(timeout_idle), "-o", part, url]
    elif shutil.which("wget"):
        cmd = ["wget", "-q", "-c", "--tries=%d" % retries, "--waitretry=30", "--timeout=%d" % timeout_idle,
               "-O", part, url]
    else:
        raise RuntimeError("neither curl nor wget on PATH")
    for attempt in range(1, retries + 1):
        p = subprocess.run(cmd)
        if p.returncode == 0:
            return True
        # curl 33 = server refuses range (file already complete or server lacks resume) -> let size check decide
        if p.returncode == 33 and os.path.exists(part):
            return True
        log("  transfer rc=%d (attempt %d/%d), resuming after back-off" % (p.returncode, attempt, retries))
        time.sleep(min(300, 30 * attempt))
    return False


def get_ena_file(row, outdir, retries, full_attempts, timeout_idle):
    final = os.path.join(outdir, row["target_file"])
    exp_md5 = row["md5"].lower()
    exp_bytes = int(row["bytes"]) if row["bytes"] else None
    if os.path.exists(final):
        size_ok = exp_bytes is None or os.path.getsize(final) == exp_bytes
        side = read_sidecar(final)
        if side == exp_md5 and size_ok:
            return "SKIP_VERIFIED", side
        if size_ok:
            obs = md5sum(final)
            if obs == exp_md5:
                write_sidecar(final, obs)
                return "SKIP_VERIFIED", obs
        bad = final + ".bad.%d" % int(time.time())
        log("  existing %s fails verification -> moved to %s" % (final, bad))
        os.replace(final, bad)
    part = final + ".part"
    for full in range(1, full_attempts + 1):
        log("  GET %s (full attempt %d/%d)" % (row["url"], full, full_attempts))
        ok = transfer(row["url"], part, retries, timeout_idle)
        if not ok or not os.path.exists(part):
            continue
        size = os.path.getsize(part)
        if exp_bytes is not None and size != exp_bytes:
            log("  size %d != expected %d" % (size, exp_bytes))
            if size > exp_bytes:
                os.remove(part)
            continue  # smaller: next attempt resumes
        obs = md5sum(part)
        if obs != exp_md5:
            log("  MD5 mismatch %s != %s -> discarding partial file" % (obs, exp_md5))
            os.remove(part)
            continue
        os.replace(part, final)
        write_sidecar(final, obs)
        return "DOWNLOADED_VERIFIED", obs
    return "FAILED", ""


def sra_cmd(tool):
    if shutil.which(tool):
        return [tool]
    sif = os.environ.get("SRA_SIF")
    runner = shutil.which("apptainer") or shutil.which("singularity")
    if sif and runner:
        return [runner, "exec", "-B", os.getcwd(), sif, tool]
    raise RuntimeError("%s not found: load the SRA toolkit module (module load SRA-Toolkit) or set SRA_SIF" % tool)


def get_sra_run(srr, rows, outdir, threads):
    finals = [os.path.join(outdir, r["target_file"]) for r in rows]
    if all(os.path.exists(f) and read_sidecar(f) for f in finals):
        return [("SKIP_PRESENT", read_sidecar(f)) for f in finals]
    tmp = os.path.join(outdir, ".sra_tmp", srr)
    os.makedirs(tmp, exist_ok=True)
    subprocess.check_call(sra_cmd("prefetch") + ["--max-size", "u", "-O", tmp, srr])
    subprocess.check_call(sra_cmd("fasterq-dump") + ["--split-3", "-e", str(threads), "-t", tmp,
                                                      "-O", tmp, os.path.join(tmp, srr)])
    gz = shutil.which("pigz") or "gzip"
    out = []
    for r, final in zip(rows, finals):
        tag = {"SE": "", "R1": "_1", "R2": "_2"}[r["mate"]]
        fq = os.path.join(tmp, srr + tag + ".fastq")
        if not os.path.exists(fq):
            out.append(("FAILED", ""))
            continue
        subprocess.check_call([gz, "-f", fq])
        os.replace(fq + ".gz", final)
        obs = md5sum(final)
        write_sidecar(final, obs)
        out.append(("SRA_NO_REF_MD5", obs))
    shutil.rmtree(tmp, ignore_errors=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--outdir", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--task", type=int, help="1-based run index (e.g. $SLURM_ARRAY_TASK_ID)")
    g.add_argument("--srr", help="run accession")
    g.add_argument("--list-tasks", action="store_true", help="print task index <TAB> run and exit")
    ap.add_argument("--retries", type=int, default=6)
    ap.add_argument("--full-attempts", type=int, default=3)
    ap.add_argument("--idle-timeout", type=int, default=300, help="abort a transfer slower than 1 kB/s for this long (s)")
    ap.add_argument("--sra-fallback", action="store_true", help="use the SRA toolkit when the ENA download fails")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "2")))
    a = ap.parse_args()

    rows = read_manifest(a.manifest)
    runs = run_list(rows)
    if a.list_tasks:
        for i, srr in enumerate(runs, 1):
            print("%d\t%s" % (i, srr))
        return 0
    if a.task is not None:
        if not 1 <= a.task <= len(runs):
            log("task %d outside 1..%d" % (a.task, len(runs)))
            return 2
        srr = runs[a.task - 1]
    else:
        srr = a.srr
    mine = [r for r in rows if r["srr"] == srr]
    if not mine:
        log("run %s not in manifest" % srr)
        return 2
    os.makedirs(a.outdir, exist_ok=True)
    os.makedirs(os.path.join(a.outdir, ".status"), exist_ok=True)
    log("run %s  sample %s  layout %s  files %d  host %s"
        % (srr, mine[0]["sample_id"], mine[0]["layout"], len(mine), os.uname()[1]))

    results = []
    if mine[0]["source"] == "SRA":
        results = get_sra_run(srr, mine, a.outdir, a.threads)
    else:
        for r in mine:
            results.append(get_ena_file(r, a.outdir, a.retries, a.full_attempts, a.idle_timeout))
        if a.sra_fallback and any(s == "FAILED" for s, _ in results):
            log("ENA failed -> SRA toolkit fallback for %s" % srr)
            results = get_sra_run(srr, mine, a.outdir, a.threads)

    for stale in glob.glob(os.path.join(a.outdir, srr + "*.part")):
        if not any(s == "FAILED" for s, _ in results):
            os.remove(stale)
    status_file = os.path.join(a.outdir, ".status", srr + ".tsv")
    with open(status_file + ".tmp", "w") as fh:
        for r, (st, md5) in zip(mine, results):
            fh.write("\t".join([srr, r["target_file"], st, md5, r["md5"],
                                time.strftime("%Y-%m-%dT%H:%M:%S"), os.uname()[1]]) + "\n")
            log("  %s  %s  %s" % (r["target_file"], st, md5))
    os.replace(status_file + ".tmp", status_file)
    return 1 if any(s == "FAILED" for s, _ in results) else 0


if __name__ == "__main__":
    sys.exit(main())

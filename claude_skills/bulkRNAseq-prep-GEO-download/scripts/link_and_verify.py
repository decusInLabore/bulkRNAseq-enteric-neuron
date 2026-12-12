#!/usr/bin/env python3
"""Verify downloaded FASTQ files against the manifest and create sample-named symlinks.

For every manifest row: file present, size == ENA bytes, MD5 == ENA md5 (from the <file>.md5 sidecar
written by fetch_fastq.py, or recomputed with --rehash - do that on a compute node, it reads every byte),
then a symlink <link-dir>/<link_name> -> <raw-dir>/<target_file> (relative by default, so the tree can move).

Samples with several runs get one link per run (<sample>_<SRR>[_R1|_R2].fastq.gz). With --concat they are
instead concatenated (gzip members concatenate losslessly) into <sample>[_R1|_R2].fastq.gz - only on request.

Writes a verification TSV and prints a summary plus the array task ids of failed runs (for resubmission).
Standard library only, Python >= 3.6. Exit 0 only when every file verified.
"""
import argparse
import csv
import hashlib
import os
import sys
from concurrent.futures import ThreadPoolExecutor

COLS = ["sample_id", "gsm", "srr", "task", "mate", "file", "exists", "bytes_expected", "bytes_observed",
        "size_ok", "md5_expected", "md5_observed", "md5_source", "md5_ok", "link", "link_ok", "status"]


def md5sum(path, bs=8 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(bs), b""):
            h.update(chunk)
    return h.hexdigest()


def sidecar(path):
    try:
        with open(path + ".md5") as fh:
            return fh.read().split()[0].lower()
    except (OSError, IndexError):
        return ""


def make_link(src, dst, relative, force):
    target = os.path.relpath(src, os.path.dirname(dst)) if relative else os.path.abspath(src)
    if os.path.islink(dst):
        if os.readlink(dst) == target:
            return True
        if not force:
            sys.stderr.write("link exists with another target (use --force): %s\n" % dst)
            return False
        os.remove(dst)
    elif os.path.exists(dst):
        sys.stderr.write("a regular file is in the way, not touched: %s\n" % dst)
        return False
    os.symlink(target, dst)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--raw-dir", required=True)
    ap.add_argument("--link-dir", required=True)
    ap.add_argument("--report", required=True, help="verification TSV to write")
    ap.add_argument("--rehash", action="store_true", help="recompute MD5 of every file (compute node only)")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--absolute", action="store_true", help="absolute instead of relative symlinks")
    ap.add_argument("--force", action="store_true", help="replace symlinks that point elsewhere")
    ap.add_argument("--no-links", action="store_true")
    ap.add_argument("--concat", action="store_true", help="concatenate multi-run samples instead of linking per run")
    a = ap.parse_args()

    with open(a.manifest) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["srr"]]
    runs = []
    for r in rows:
        if r["srr"] not in runs:
            runs.append(r["srr"])
    task_of = {s: i for i, s in enumerate(runs, 1)}
    paths = [os.path.join(a.raw_dir, r["target_file"]) for r in rows]

    def observe(p):
        if not os.path.exists(p):
            return (False, "", "", "")
        size = str(os.path.getsize(p))
        if a.rehash:
            return (True, size, md5sum(p), "rehash")
        return (True, size, sidecar(p), "sidecar")

    with ThreadPoolExecutor(max_workers=max(1, a.threads)) as ex:
        obs = list(ex.map(observe, paths))

    if not a.no_links:
        os.makedirs(a.link_dir, exist_ok=True)
    out, failed_runs = [], []
    concat_groups = {}
    for r, p, (ex_, size, md5, src) in zip(rows, paths, obs):
        size_ok = ex_ and (not r["bytes"] or size == r["bytes"])
        if r["source"] == "SRA" and not r["md5"]:
            md5_ok = ex_ and bool(md5)  # no ENA reference: presence of an observed MD5 only
        else:
            md5_ok = ex_ and md5 == r["md5"].lower()
        link, link_ok = "", ""
        multi = r["runs_in_sample"] not in ("", "0", "1")
        if a.concat and multi:
            cname = r["sample_id"] + ("" if r["mate"] == "SE" else "_" + r["mate"]) + ".fastq.gz"
            concat_groups.setdefault(cname, []).append((p, size_ok and md5_ok))
            link = os.path.join(a.link_dir, cname)
        elif not a.no_links and ex_ and size_ok and md5_ok:
            link = os.path.join(a.link_dir, r["link_name"])
            link_ok = str(make_link(p, link, not a.absolute, a.force))
        ok = bool(size_ok and md5_ok and (a.no_links or link_ok in ("True", "") ))
        if not ok and r["srr"] not in failed_runs:
            failed_runs.append(r["srr"])
        out.append({"sample_id": r["sample_id"], "gsm": r["gsm"], "srr": r["srr"], "task": task_of[r["srr"]],
                    "mate": r["mate"], "file": p, "exists": ex_, "bytes_expected": r["bytes"],
                    "bytes_observed": size, "size_ok": size_ok, "md5_expected": r["md5"],
                    "md5_observed": md5, "md5_source": src, "md5_ok": md5_ok, "link": link,
                    "link_ok": link_ok, "status": "OK" if ok else "FAIL"})

    for cname, parts in concat_groups.items():
        dst = os.path.join(a.link_dir, cname)
        if all(okp for _, okp in parts) and not os.path.exists(dst):
            with open(dst + ".tmp", "wb") as fo:
                for pth, _ in sorted(parts):
                    with open(pth, "rb") as fi:
                        while True:
                            b = fi.read(8 << 20)
                            if not b:
                                break
                            fo.write(b)
            os.replace(dst + ".tmp", dst)

    with open(a.report, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)

    n_ok = sum(1 for o in out if o["status"] == "OK")
    n_md5 = sum(1 for o in out if o["md5_ok"])
    total = sum(int(o["bytes_observed"]) for o in out if o["bytes_observed"])
    print("files=%d verified_OK=%d md5_ok=%d runs=%d total_bytes=%d (%.2f GB) md5_source=%s report=%s"
          % (len(out), n_ok, n_md5, len(runs), total, total / 1e9, "rehash" if a.rehash else "sidecar", a.report))
    if failed_runs:
        print("FAILED runs: %s" % ",".join(failed_runs))
        print("resubmit array tasks: %s" % ",".join(str(task_of[s]) for s in failed_runs))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

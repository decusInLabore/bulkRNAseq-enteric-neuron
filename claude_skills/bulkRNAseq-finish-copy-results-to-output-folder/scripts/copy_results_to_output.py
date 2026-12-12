#!/usr/bin/env python3
"""copy_results_to_output.py - deliver the rendered reports to the lab's BABS outputs folder
(skill bulkRNAseq-finish-copy-results-to-output-folder).

    python copy_results_to_output.py --project <project folder> --metadata <design/<id>.metadata.json> [--dry-run]
        [--outputs-root /nemo/stp/babs/outputs] [--lab-folder <lab folder>] [--src html_local]

Target:  <outputs-root>/<lab folder>/<scientist>/<analyst>/<project folder name>/analysis_report/
  lab folder  = lab name, lower case, words joined by '-', + first-name initial of the lab head
                (Pachnis + Vassilis -> pachnisv); metadata fields `labname`, `lab_head`
  scientist   = first.last of `scientist` (Yuuki Obata -> yuuki.obata)
  analyst     = first.last of `analyst`   (Stefan Boeing -> stefan.boeing)
Rules
  1. Every level of the path is looked up before anything is created. A level that exists under a slightly
     different spelling (case, '-', '.', '_', spaces, trailing blanks) is REPORTED; the script stops if a variant
     exists and the exact name does not (the analyst decides), and it never writes into a variant.
  2. Missing levels are created one by one (mkdir, no chmod: new folders inherit the lab's ACL).
  3. html_local/ is copied to <target>/analysis_report/ via a temporary name; an existing analysis_report/ is
     renamed outdated_analysis_report_<YYYYMMDD[_HHMM]> first (nothing is deleted).
  4. Permissions on the copied content only: folders 755, files 644.
  5. Verification: same relative file list and sizes as the source; a manifest JSON is written to the project's
     workdir (not into the lab folder).
  6. Lab-side path: /nemo/lab/<lab folder>/data/STPs/babs/inputs/<scientist>/<analyst>/<project>/analysis_report
     (the lab's `inputs` is a link to its BABS outputs folder). It must resolve to the delivered folder; the result
     (`lab_path`, `lab_path_verified`) goes into the manifest and is what the bioLOGIC Report section quotes
     (biologic_filesystem_section.R, STEP=report_filesystem).
"""
import argparse, json, os, re, shutil, sys, time
from pathlib import Path


def norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def person_slug(name):
    parts = re.sub(r"\s+", " ", name.strip()).split(" ")
    return ".".join(p.lower() for p in (parts[0], parts[-1]))


def lab_slug(labname, lab_head):
    return re.sub(r"[\s_]+", "-", labname.strip().lower()) + lab_head.strip()[0].lower()


def find_level(parent: Path, name: str):
    """(exact path or None, [variant names]) for one path level."""
    if not parent.is_dir():
        return None, []
    exact = parent / name
    try:
        entries = os.listdir(parent)
    except PermissionError:
        entries = []
    variants = [e for e in entries if e != name and norm(e) == norm(name)]
    return (exact if exact.is_dir() else None), variants


def walk(root: Path, levels, create, log):
    cur = root
    for name in levels:
        exact, variants = find_level(cur, name)
        if variants:
            log.append(f"variant spelling(s) of '{name}' in {cur}: {[repr(v) for v in variants]}")
        if exact is None:
            if variants:
                raise SystemExit(f"STOP: '{name}' does not exist in {cur} but {variants!r} do - decide which to use "
                                 f"(--lab-folder or fix the metadata) before anything is created")
            log.append(f"create {cur / name}")
            if create:
                (cur / name).mkdir()
        else:
            log.append(f"exists {exact}")
        cur = cur / name
    return cur


def inventory(root: Path):
    out = {}
    for d, _, files in os.walk(root):
        for f in files:
            p = Path(d) / f
            out[str(p.relative_to(root))] = p.stat().st_size
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True); ap.add_argument("--metadata", required=True)
    ap.add_argument("--outputs-root", default="/nemo/stp/babs/outputs"); ap.add_argument("--lab-folder")
    ap.add_argument("--src", default="html_local"); ap.add_argument("--dest-name", default="analysis_report")
    ap.add_argument("--lab-root", default="/nemo/lab")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--verify-only", action="store_true",
                    help="check an existing delivery (files, modes, lab-side path) and write a manifest; no copy")
    a = ap.parse_args()
    project = Path(a.project)
    m = json.load(open(a.metadata))["project"]
    for k in ("labname", "lab_head", "scientist", "analyst"):
        if not m.get(k):
            sys.exit(f"metadata field project.{k} missing")
    lab = a.lab_folder or lab_slug(m["labname"], m["lab_head"])
    levels = [lab, person_slug(m["scientist"]), person_slug(m["analyst"]), project.name]
    root = Path(a.outputs_root)
    log = [f"outputs root {root}", f"lab folder '{lab}' (labname {m['labname']!r}, lab head {m['lab_head']!r})"]
    lab_like = [e for e in os.listdir(root) if norm(m["labname"]) in norm(e)]
    log.append(f"lab-name folders under {root}: {[repr(e) for e in lab_like]}")
    target = walk(root, levels, create=not (a.dry_run or a.verify_only), log=log)
    src = project / a.src
    if not src.is_dir():
        sys.exit(f"source {src} missing")
    dest = target / a.dest_name
    old = None
    if dest.exists() and not a.verify_only:
        old = target / f"outdated_{a.dest_name}_{time.strftime('%Y%m%d')}"
        if old.exists():
            old = target / f"outdated_{a.dest_name}_{time.strftime('%Y%m%d_%H%M')}"
        log.append(f"rename existing {dest.name} -> {old.name}")
    log.append(f"{'verify' if a.verify_only else 'copy'} {src} -> {dest}")
    lab_path = Path(a.lab_root) / lab / "data" / "STPs" / "babs" / "inputs" / Path(*levels[1:]) / a.dest_name
    log.append(f"lab-side path {lab_path}")
    print("\n".join(log))
    if a.dry_run:
        print("dry run: nothing created or copied"); return
    if a.verify_only:
        if not dest.is_dir():
            sys.exit(f"verify-only: {dest} does not exist")
    else:
        tmp = target / f".{a.dest_name}.incoming"
        if tmp.exists():
            sys.exit(f"{tmp} exists from an interrupted run - inspect it first")
        shutil.copytree(src, tmp, symlinks=False)
        for d, _, files in os.walk(tmp):
            os.chmod(d, 0o755)
            for f in files:
                os.chmod(Path(d) / f, 0o644)
        if old:
            dest.rename(old)
        tmp.rename(dest)
    s_inv, d_inv = inventory(src), inventory(dest)
    ok = s_inv == d_inv
    bad_perm = [str(p) for p in [dest, *dest.rglob("*")]
                if (p.is_dir() and (p.stat().st_mode & 0o777) != 0o755)
                or (p.is_file() and (p.stat().st_mode & 0o777) != 0o644)]
    try:
        lab_ok = os.path.samefile(lab_path, dest)
    except OSError:
        lab_ok = False
    man = dict(source=str(src), target=str(dest), lab_path=str(lab_path), lab_path_verified=lab_ok,
               previous_copy=str(old) if old else None, files=len(d_inv),
               bytes=sum(d_inv.values()), identical_file_list_and_sizes=ok, permission_exceptions=bad_perm[:20],
               mode="verify-only" if a.verify_only else "copy", checked=time.strftime("%Y-%m-%d %H:%M"), log=log)
    mf = project / "workdir" / "output_delivery" / f"{project.name}.output_delivery.{time.strftime('%Y%m%d_%H%M')}.json"
    mf.parent.mkdir(parents=True, exist_ok=True); mf.write_text(json.dumps(man, indent=1))
    print(json.dumps({k: v for k, v in man.items() if k != "log"}, indent=1)); print("manifest:", mf)
    if not ok or bad_perm:
        sys.exit("verification failed")
    if not lab_ok:
        print(f"WARNING: {lab_path} does not resolve to the delivered folder - do not quote it in the Report")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""capture_nfcore_provenance.py - read an nf-core/rnaseq results folder and write the input-data record
and a methods snippet for the report (skill bulkRNAseq-main-locate-input-data).

    python capture_nfcore_provenance.py --project-id GSE140291 \
        --primary   <.../primary_data/<run_folder>> \
        --processed <.../rnaseq-results> \
        --level gene --outdir <dir>

Writes <outdir>/<project_id>.input_data.yaml and <outdir>/<project_id>.nfcore_methods.md, and copies the
nf-core samplesheet next to them when it can be read. Nothing is guessed: a value that cannot be read from
the folder is written as ASK.

Run metadata is read from whichever of these a run left behind, in this order of preference:
  1. pipeline_info/pipeline_report.txt        (written when the run was given --email / --email_on_fail)
  2. the Nextflow execution report HTML        (-with-report, written into the launch directory)
  3. .nextflow.log in the launch directory     (run name, full command line, profile, revision)
Pipeline and Nextflow versions always come from pipeline_info/*software_mqc_versions.yml when present.
"""
import argparse
import json
import os
import re
import shutil
from pathlib import Path

ASK = "ASK"


def _versions(pipeline_info):
    """software versions file -> {process: {tool: version}} (minimal 2-level YAML parser, no pyyaml needed)."""
    hits = sorted(pipeline_info.glob("*software_mqc_versions.yml"))
    out = {}
    if not hits:
        return out
    block = None
    for line in hits[0].read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if not line.startswith((" ", "\t")):
            block = line.rstrip(":").strip()
            out[block] = {}
        elif block is not None and ":" in line:
            k, _, v = line.strip().partition(":")
            out[block][k.strip()] = v.strip().strip('"')
    return out


def tool_version(versions, tool):
    for proc in versions.values():
        for k, v in proc.items():
            if k.lower() == tool.lower():
                return v
    return ASK


def workflow_block(versions):
    """the 'Workflow:' block of the versions file -> (pipeline name, pipeline version)."""
    for proc, tools in versions.items():
        if proc.lower() == "workflow":
            for k, v in tools.items():
                if "/" in k:
                    return k, v
    return ASK, ASK


def _flatten_html(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", text))


def read_pipeline_report_txt(pipeline_info):
    """pipeline_info/pipeline_report.txt -> run metadata (empty dict when the file is absent)."""
    report = pipeline_info / "pipeline_report.txt"
    if not report.exists():
        return {}
    text = report.read_text()
    got = {}
    m = re.search(r"(nf-core/\S+)\s+(v\S+)", text)
    if m:
        got["pipeline"], got["pipeline_version"] = m.group(1), m.group(2)
    m = re.search(r"command used to launch the workflow was as follows:\s*\n\s*\n\s*(.+)", text)
    if m:
        got["command"] = m.group(1).strip()
    for key, pat in [("run_name", r"Run Name:\s*(\S+)"),
                     ("completed_at", r"completed at\s+(\S+)"),
                     ("duration", r"duration:\s*([^)]+)\)"),
                     ("profile", r"- profile:\s*(\S+)"),
                     ("launch_dir", r"- launchDir:\s*(\S+)"),
                     ("work_dir", r"- workDir:\s*(\S+)"),
                     ("container_engine", r"- containerEngine:\s*(\S+)"),
                     ("user", r"- userName:\s*(\S+)")]:
        m = re.search(pat, text)
        if m:
            got[key] = m.group(1).strip()
    got["metadata_source"] = str(report)
    return got


def read_execution_report_html(search_dirs):
    """Nextflow -with-report HTML -> start/end time, duration, Nextflow version, launch and work dir."""
    reports = []
    for d in search_dirs:
        reports += sorted(Path(d).glob("*report*.html"))
    for path in reversed(reports):          # newest attempt last
        flat = _flatten_html(path)
        if "Nextflow workflow report" not in flat:
            continue
        got = {"metadata_source": str(path)}
        m = re.search(r"Run times\s+(\S+ \S+)\s+-\s+(\S+ \S+)\s+\(\s*duration:\s*([^)]+?)\s*\)", flat)
        if m:
            got["started_at"], got["completed_at"], got["duration"] = m.group(1), m.group(2), m.group(3)
        for key, pat in [("nextflow_version", r"Nextflow version\s+version\s+([0-9][^,\s]*)"),
                         ("launch_dir", r"Launch directory\s+(/\S+)"),
                         ("work_dir", r"Work directory\s+(/\S+)"),
                         ("container_engine", r"Container engine\s+(\S+)")]:
            m = re.search(pat, flat)
            if m:
                got[key] = m.group(1)
        return got
    return {}


def read_nextflow_log(search_dirs):
    """.nextflow.log -> run name, launch command, profile, pipeline revision."""
    for d in search_dirs:
        log = Path(d) / ".nextflow.log"
        if not log.exists():
            continue
        got = {"metadata_source": str(log)}
        with log.open(encoding="utf-8", errors="replace") as fh:
            for i, line in enumerate(fh):
                if i > 4000:
                    break
                m = re.search(r"\$> (nextflow .+)$", line)
                if m and "command" not in got:
                    got["command"] = m.group(1).strip()
                m = re.search(r"Run name: (\S+)", line)
                if m and "run_name" not in got:
                    got["run_name"] = m.group(1)
                if "command" in got and "run_name" in got:
                    break
        cmd = got.get("command", "")
        m = re.search(r"-profile\s+(\S+)", cmd)
        if m:
            got["profile"] = m.group(1)
        m = re.search(r"\s-r\s+(\S+)", cmd)
        if m:
            got["revision"] = m.group(1)
        m = re.search(r"-work-dir\s+(\S+)", cmd)
        if m:
            got["work_dir"] = m.group(1)
        with log.open(encoding="utf-8", errors="replace") as fh:    # bounded read: the session dump is near the top
            head = fh.read(400000)
        m = re.search(r"userName\s*:\s*(\S+)", head)
        if m:
            got["user"] = m.group(1)
        return got
    return {}


def multiqc_version(report_html):
    """MultiQC writes no entry in the nf-core versions file; its version sits in the report data folder."""
    if not report_html or report_html == ASK:
        return ASK
    data = Path(report_html).parent / (Path(report_html).stem + "_data") / "multiqc_data.json"
    if not data.exists():
        return ASK
    try:
        return str(json.loads(data.read_text()).get("config_version", ASK))
    except (ValueError, OSError):
        return ASK


def parse_reference(fasta, gtf):
    """-> dict(species, genome_build, annotation_source, annotation_release, fasta, gtf)"""
    ref = {"fasta": fasta or ASK, "gtf": gtf or ASK, "species": ASK,
           "genome_build": ASK, "annotation_source": ASK, "annotation_release": ASK}
    text = "%s %s" % (fasta or "", gtf or "")
    m = re.search(r"/(ensembl|gencode|refseq|igenomes)/", text, re.I)
    if m:
        ref["annotation_source"] = m.group(1).lower()
    m = re.search(r"/genomes/([a-z]+_[a-z]+)/", text)
    if m:
        ref["species"] = m.group(1)
    # build from the reference path (.../<source>/<BUILD>/genome/...), else from the GTF file name
    m = re.search(r"/(?:ensembl|gencode|refseq|igenomes)/([^/]+)/", text, re.I)
    if not m:
        m = re.match(r"[A-Z][a-z]+_[a-z]+\.([^.]+)\.", os.path.basename(gtf or ""))
    if m:
        ref["genome_build"] = m.group(1)
    m = re.search(r"release[-_]?(\d+)", gtf or "", re.I) or re.search(r"\.(\d+)\.gtf", gtf or "")
    if m:
        ref["annotation_release"] = m.group(1)
    m = re.search(r"([A-Z][a-z]+_[a-z]+)\.", os.path.basename(gtf or ""))
    if m and ref["species"] == ASK:
        ref["species"] = m.group(1).lower()
    return ref


def quant_tool(aligner):
    """aligner setting -> the quantification tool whose merged tables to prefer."""
    a = (aligner or "").lower()
    for tool in ["rsem", "salmon", "kallisto"]:
        if tool in a:
            return tool
    return ""


def merged_tables(results_dir, aligner):
    """every *.merged.*.tsv under the results folder, grouped by what it holds.

    Returns (tables, picks) where picks maps 'counts'/'tpm'/'lengths'/'counts_scaled'/
    'counts_length_scaled' to {'gene': path, 'transcript': path} for the preferred quantification tool.
    """
    tables = {str(p): p.name for p in sorted(Path(results_dir).rglob("*.merged.*.tsv"))}
    tool = quant_tool(aligner)
    kinds = {"counts": r"_counts\.tsv$", "tpm": r"_tpm\.tsv$", "lengths": r"_lengths\.tsv$",
             "counts_scaled": r"_counts_scaled\.tsv$", "counts_length_scaled": r"_counts_length_scaled\.tsv$"}
    picks = {}
    for kind, suffix in kinds.items():
        for level in ["gene", "transcript"]:
            hits = [p for p, n in tables.items() if re.search(level + suffix, n)]
            if tool:
                preferred = [p for p in hits if os.path.basename(p).startswith(tool + ".")]
                hits = preferred or hits
            if hits:
                picks.setdefault(kind, {})[level] = sorted(hits)[0]
    return tables, picks


def bam_summary(results_dir, params):
    """alignment files published with --save_align_intermeds, summarised rather than listed in full."""
    bams = sorted(Path(results_dir).rglob("*.bam"))
    if not bams:
        return {"bam_files": "not available",
                "bam_note": "no .bam under the results folder; save_align_intermeds=%s"
                            % params.get("save_align_intermeds", ASK)}
    by_dir = {}
    for b in bams:
        by_dir.setdefault(str(b.parent), []).append(b.name)
    main = max(by_dir, key=lambda d: len(by_dir[d]))
    suffixes = sorted({re.sub(r"^[^.]+\.", "", n) for n in by_dir[main]})
    return {"bam_files": "available", "bam_dir": main, "n_bam_files": len(bams),
            "bam_per_sample": sorted(suffixes), "bam_index": "*.bai alongside the sorted BAMs"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-id", required=True)
    ap.add_argument("--primary", required=True, help="primary_data run folder (fastq, fastqc, fastq_screen, multiqc)")
    ap.add_argument("--processed", default="", help="nf-core/rnaseq results folder; empty if none")
    ap.add_argument("--level", default="gene", choices=["gene", "transcript"])
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    primary = Path(a.primary)

    rec = {"project_id": a.project_id, "quantification_level": a.level}
    prim = {"run_folder": str(primary), "run_id": primary.name}
    for sub in ["fastq", "fastqc", "fastq_screen", "multiqc"]:
        p = primary / sub
        prim[sub] = str(p.resolve()) if p.exists() else "not present"
    prim["n_fastq_files"] = len(list((primary / "fastq").glob("*.fastq.gz"))) if (primary / "fastq").exists() else ASK
    rec["primary_data"] = prim

    nf = {"available": bool(a.processed)}
    if a.processed:
        pr = Path(a.processed)
        pi = pr / "pipeline_info"
        nf["results_dir"] = str(pr)

        params, params_files = {}, sorted(pi.glob("params_*.json"))
        if params_files:
            params = json.loads(params_files[-1].read_text())       # the latest attempt, not the first
            nf["params_file"] = str(params_files[-1])
            if len(params_files) > 1:
                nf["n_launch_attempts"] = len(params_files)
                nf["launch_attempts_note"] = ("%d params files in pipeline_info: the run was resumed; "
                                              "values above come from the latest" % len(params_files))

        versions = _versions(pi)
        pipeline, pipeline_version = workflow_block(versions)
        nf["pipeline"], nf["pipeline_version"] = pipeline, pipeline_version

        # run metadata: pipeline_report.txt first, then the execution report HTML, then .nextflow.log
        meta = {}
        txt = read_pipeline_report_txt(pi)
        search_dirs = [d for d in dict.fromkeys([txt.get("launch_dir"), str(pr.parent)]) if d and Path(d).exists()]
        html = read_execution_report_html(search_dirs)
        search_dirs = [d for d in dict.fromkeys(search_dirs + [html.get("launch_dir")]) if d and Path(d).exists()]
        log = read_nextflow_log(search_dirs)
        for src in [log, html, txt]:                                 # later sources win
            meta.update({k: v for k, v in src.items() if v and k != "metadata_source"})
        nf["metadata_sources"] = [s for s in [txt.get("metadata_source"), html.get("metadata_source"),
                                              log.get("metadata_source")] if s] or ASK
        for key in ["run_name", "command", "profile", "revision", "started_at", "completed_at", "duration",
                    "launch_dir", "work_dir", "container_engine", "user"]:
            nf[key] = meta.get(key, ASK)
        if nf["pipeline"] == ASK and meta.get("pipeline"):
            nf["pipeline"], nf["pipeline_version"] = meta["pipeline"], meta.get("pipeline_version", ASK)

        nf["aligner"] = params.get("aligner", ASK)
        nf["pseudo_aligner"] = params.get("pseudo_aligner") or "none"
        nf["save_align_intermeds"] = params.get("save_align_intermeds", ASK)
        nf["versions"] = {t: tool_version(versions, t) for t in
                          ["nextflow", "star", "rsem", "salmon", "samtools", "trimgalore", "fastqc", "multiqc"]}
        if nf["versions"]["nextflow"] == ASK and meta.get("nextflow_version"):
            nf["versions"]["nextflow"] = meta["nextflow_version"]
        nf["reference"] = parse_reference(params.get("fasta"), params.get("gtf"))
        if params.get("rsem_index") or params.get("star_index"):
            nf["reference"]["prebuilt_index"] = params.get("rsem_index") or params.get("star_index")

        sheet_name = params.get("input", "")
        sheet = Path(sheet_name)
        if sheet_name and not sheet.is_absolute() and nf.get("launch_dir", ASK) != ASK:
            sheet = Path(nf["launch_dir"]) / sheet_name
        nf["samplesheet"] = str(sheet) if sheet_name else ASK
        if sheet_name and sheet.exists():
            dest = out / ("%s.nfcore_samplesheet.csv" % a.project_id)
            if not (dest.exists() and os.path.samefile(sheet, dest)):
                shutil.copyfile(sheet, dest)
            nf["samplesheet_copy"] = str(dest)
            rows = [l for l in sheet.read_text().splitlines() if l.strip()]
            nf["samplesheet_n_samples"] = len(rows) - 1
            nf["samplesheet_header"] = rows[0] if rows else ASK
        else:
            nf["samplesheet_copy"] = ASK

        tables, picks = merged_tables(pr, nf["aligner"])
        nf["counts_files"] = picks.get("counts", ASK)
        nf["tpm_files"] = picks.get("tpm", ASK)
        nf["counts_used"] = picks.get("counts", {}).get(a.level, ASK)
        nf["tpm_used"] = picks.get("tpm", {}).get(a.level, ASK)
        for kind in ["counts_scaled", "counts_length_scaled", "lengths"]:
            if picks.get(kind, {}).get(a.level):
                nf.setdefault("other_tables", {})[kind] = picks[kind][a.level]
        mq = sorted(pr.glob("multiqc/*/multiqc_report.html")) or sorted(pr.glob("multiqc/multiqc_report.html"))
        nf["multiqc_report"] = str(mq[0]) if mq else ASK
        if nf["versions"]["multiqc"] == ASK:
            nf["versions"]["multiqc"] = multiqc_version(nf["multiqc_report"])
        nf.update(bam_summary(pr, params))
    rec["nfcore_rnaseq"] = nf

    def dump(obj, ind=0):
        lines, pad = [], "  " * ind
        for k, v in obj.items():
            if isinstance(v, dict):
                lines.append("%s%s:" % (pad, k))
                lines.extend(dump(v, ind + 1))
            elif isinstance(v, (list, tuple)):
                lines.append("%s%s:" % (pad, k))
                lines.extend('%s  - "%s"' % (pad, str(i).replace('"', "'")) for i in v)
            elif isinstance(v, bool):
                lines.append("%s%s: %s" % (pad, k, "true" if v else "false"))
            else:
                s = str(v)
                lines.append('%s%s: "%s"' % (pad, k, s.replace('"', "'")) if (" " in s or ":" in s)
                             else "%s%s: %s" % (pad, k, s))
        return lines

    yaml_path = out / ("%s.input_data.yaml" % a.project_id)
    yaml_path.write_text("# %s input data record (skill bulkRNAseq-main-locate-input-data)\n"
                         "# Paths confirmed by the analyst; everything else read from the folders above.\n"
                         "# A value written as ASK could not be read and must be confirmed.\n\n" % a.project_id
                         + "\n".join(dump(rec)) + "\n")

    md = ["## Sequencing and primary processing", ""]
    md.append("Libraries were sequenced in run `%s`; FASTQ files, FastQC, fastq_screen and the run MultiQC report "
              "are held in `%s`." % (prim["run_id"], prim["run_folder"]))
    if nf["available"]:
        r = nf["reference"]
        md.append("")
        md.append("Reads were processed with %s %s (Nextflow %s, profile `%s`, %s containers), aligner `%s`. "
                  "Reads were mapped to the %s %s genome and quantified against the %s %s annotation "
                  "(`%s`). %s-level counts (`%s`) and TPM values (`%s`) were used for this analysis."
                  % (nf["pipeline"], nf["pipeline_version"], nf["versions"]["nextflow"], nf["profile"],
                     nf["container_engine"], nf["aligner"], r["species"].replace("_", " "), r["genome_build"],
                     r["annotation_source"], r["annotation_release"], os.path.basename(r["gtf"]),
                     a.level.capitalize(), os.path.basename(str(nf["counts_used"])),
                     os.path.basename(str(nf["tpm_used"]))))
        md.append("")
        md.append("Tool versions: " + ", ".join("%s %s" % (k, v) for k, v in nf["versions"].items() if v != ASK) + ".")
        md.append("")
        md.append("Pipeline command:")
        md.append("")
        md.append("```bash\n%s\n```" % nf["command"])
        md.append("")
        md.append("Samplesheet: `%s` (%s samples)." % (nf["samplesheet"], nf.get("samplesheet_n_samples", ASK)))
    md_path = out / ("%s.nfcore_methods.md" % a.project_id)
    md_path.write_text("\n".join(md) + "\n")

    print("written", yaml_path)
    print("written", md_path)
    if nf.get("samplesheet_copy", ASK) != ASK:
        print("written", nf["samplesheet_copy"])


if __name__ == "__main__":
    main()

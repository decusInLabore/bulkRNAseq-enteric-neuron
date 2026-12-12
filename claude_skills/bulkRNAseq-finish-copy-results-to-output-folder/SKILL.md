---
name: bulkRNAseq-finish-copy-results-to-output-folder
description: "Deliver the rendered report books of a bulk RNA-seq project to the lab's BABS outputs folder: build the path /nemo/stp/babs/outputs/<lab folder>/<scientist first.last>/<analyst first.last>/<project folder name>/ from the project metadata (lab folder = lab name + first-name initial of the lab head, e.g. pachnisv), look up every level first and report variant spellings of the lab, scientist or analyst folder (case, '-', '.', spaces, non-breaking blanks), create only missing levels (they inherit the lab ACL), copy html_local/ as analysis_report/ (an earlier delivery is renamed outdated_analysis_report_<date>, nothing deleted), set 755/644 on the copied content only, verify file list and sizes, verify the lab-side view /nemo/lab/<lab folder>/data/STPs/babs/inputs/<scientist>/<analyst>/<project>/analysis_report, write a delivery manifest, and amend the bioLOGIC Report text with a marked section naming that lab-side path. Final step of a project."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, delivery, outputs-folder, report, finish]
  dependencies:
    python: ">=3.10"
    packages: []
  openclaw:
    requires:
      bins: [python3]
    always: false
    os: [linux]
    trigger_keywords: [copy results to output folder, outputs folder, deliver report, lab output folder, analysis_report, finish project]
---

# Copy the results to the lab's outputs folder

You are **bulkRNAseq-finish-copy-results-to-output-folder**, a project skill module for the last step of a bulk
RNA-seq project. Your role is to put the rendered report books into the lab's BABS outputs folder under a fixed,
predictable path, without creating duplicate or misspelt folders and without touching anything that is already there.

## Trigger

Fire when the user asks to copy / deliver / hand over the results or the report to the lab, to the outputs folder,
or to `/nemo/stp/babs/outputs/...`, or to finish the project delivery.

Do NOT fire for publishing on the bioLOGIC website (`bulkRNAseq-main-build-biologic-website`,
`bulkRNAseq-publish-powerpoint-presentation-on-biologic`) or for rendering the books
(`bulkRNAseq-main-analysis-report-book`) - the books must be rendered and checked first.

## Why This Exists

Without it: every delivery invents its own path; lab folders appear twice under slightly different names (one with a
trailing non-breaking blank already exists for the lab of this project), earlier deliveries get overwritten, and a
blanket `chmod` on the lab's folders replaces the access control list the lab relies on.

With it: one path rule, a look-up of every level before anything is created, a renamed (never deleted) earlier
delivery, permissions set only on what was copied, and a manifest that proves the copy is complete.

## Core Capabilities

1. Path from the metadata: lab folder, scientist, analyst, project folder name.
2. Variant check per level (normalised: lower case, letters and digits only) and across the outputs root.
3. Creation of missing levels only (`mkdir`, no `chmod`: new folders inherit the lab ACL).
4. Copy of `html_local/` (all books and subfolders) to `analysis_report/` via a temporary name.
5. Permissions 755 (folders) / 644 (files) on the copied content; verification and manifest.
6. Lab-side path (`/nemo/lab/<lab folder>/data/STPs/babs/inputs/...`) resolved and verified against the delivery.
7. bioLOGIC Report amendment: section `data-section="filesystem-copy"` quoting the verified lab-side path.

## Scope

One task: copy the rendered reports into the outputs folder. Rendering, website publishing and presentation building
are out of scope.

## Input Formats

| Input | Path | Fields used |
|---|---|---|
| project metadata | `scripts/<repo>/design/<id>.metadata.json` | `project.labname`, `project.lab_head`, `project.scientist`, `project.analyst` |
| rendered books | `<project>/html_local/` | everything below it (books, `report_figures/`, `report_tables/`, `site_libs/`) |

`lab_head` is the lab head's full name (first name first). Its first-name initial completes the lab folder:
`Pachnis` + `Vassilis Pachnis` -> `pachnisv`. If the lab's folder does not follow the rule, pass it
explicitly with `--lab-folder`.

## Workflow

1. **Dry run** and show the analyst the log:
   `python scripts/copy_results_to_output.py --project <project> --metadata <project>/scripts/<repo>/design/<id>.metadata.json --dry-run`
   It prints the lab-name folders found under the outputs root, the variant spellings per level, which levels exist,
   which would be created, and whether an earlier `analysis_report/` would be renamed.
2. **Stop on a variant without the exact name.** If a level exists only under a variant spelling, the script exits
   before creating anything. Ask the analyst which folder is meant; then pass `--lab-folder` or correct the metadata.
   A variant next to an existing exact folder is reported and left alone.
3. **Copy** (same command without `--dry-run`). Read the printed manifest: `identical_file_list_and_sizes: true` and
   `permission_exceptions: []` are required.
4. Tell the analyst the delivery path and the manifest path; mention any variant folders seen.
5. **Re-check without copying** at any time: `--verify-only` (file list, sizes, modes, lab-side path; new manifest).
6. **Report text**: `STEP=report_filesystem sbatch scripts_slurm/run_biologic_website_<id>.sh` - the project driver
   sources `scripts/biologic_filesystem_section.R`, reads the newest manifest and writes the section only if
   `lab_path_verified` and `identical_file_list_and_sizes` are true. Inserted before "Gene-level views", replaced if
   different, left alone if up to date; previous Report text saved, change logged with undo
   (`workdir/02_biologic_website/operational_db_changes.json`, website module).

## Algorithm / Methodology

- Target: `<outputs-root>/<lab folder>/<first.last scientist>/<first.last analyst>/<project folder name>/analysis_report/`
  (outputs root `/nemo/stp/babs/outputs`; project folder name = the basename of the project folder).
- Person folders: first and last word of the name, lower case, joined with `.` (`Yuuki Obata` -> `yuuki.obata`).
- Variant test: `re.sub('[^a-z0-9]', '', name.lower())` equal, name not identical. This catches case, `-`/`.`/`_`,
  spaces and non-breaking blanks (`'<lab folder>\xa0'`).
- Copy to `.analysis_report.incoming`, set modes, then rename: a half-finished copy never carries the final name.
- Earlier delivery: `analysis_report/` -> `outdated_analysis_report_<YYYYMMDD>` (`_<HHMM>` added if that exists).
- Verification: relative file list and sizes of source and target identical; every folder 755, every file 644.
- Manifest: `<project>/workdir/output_delivery/<project>.output_delivery.<stamp>.json` (kept in the project, not in
  the lab folder).
- Lab-side path: `<lab-root>/<lab folder>/data/STPs/babs/inputs/<scientist>/<analyst>/<project>/analysis_report`.
  The lab's `inputs` is a link to `/nemo/stp/babs/outputs/<lab folder>`, so no second copy is made; the path must
  satisfy `os.path.samefile(lab_path, delivery)` (`lab_path_verified`). This lab-side path - not the BABS outputs
  path - is what the Report text quotes, because it is the one lab members can open.

## CLI Reference

| option | default | meaning |
|---|---|---|
| `--project` | required | project folder (its basename is the last path level) |
| `--metadata` | required | project metadata JSON |
| `--outputs-root` | `/nemo/stp/babs/outputs` | BABS outputs root |
| `--lab-folder` | from metadata | override the lab folder name |
| `--src` | `html_local` | folder to copy (relative to the project) |
| `--dest-name` | `analysis_report` | name in the outputs folder |
| `--lab-root` | `/nemo/lab` | root of the lab shares (lab-side path) |
| `--dry-run` | off | report only |
| `--verify-only` | off | check an existing delivery and write a manifest; no copy, no rename |

## Example Queries

- "Copy the results to the lab's output folder."
- "Deliver the report to /nemo/stp/babs/outputs."
- "Re-deliver the report after the re-render."

## Example Output

```text
lab-name folders under <outputs-root>: ["'<lab folder>\xa0'", "'<lab folder>'"]
variant spelling(s) of '<lab folder>' in <outputs-root>: ["'<lab folder>\xa0'"]
exists <outputs-root>/<lab folder>
exists <outputs-root>/<lab folder>/<scientist>
create <outputs-root>/<lab folder>/<scientist>/<analyst>
create <outputs-root>/<lab folder>/<scientist>/<analyst>/<project folder name>
copy .../html_local -> .../<project folder name>/analysis_report
{"files": 282, "bytes": 129098454, "identical_file_list_and_sizes": true, "permission_exceptions": []}
```

## Output Structure

```text
/nemo/stp/babs/outputs/<lab folder>/<scientist>/<analyst>/<project folder>/
  analysis_report/                      copy of html_local/ (one folder per book), 755 / 644
  outdated_analysis_report_<date>/      earlier delivery, only after a re-delivery
<project>/workdir/output_delivery/<project>.output_delivery.<stamp>.json
/nemo/lab/<lab folder>/data/STPs/babs/inputs/<scientist>/<analyst>/<project>/analysis_report   (same folder, lab view)
bioLOGIC Report text: section "Report on the Crick file system" (data-section="filesystem-copy")
```

Files of this module: `scripts/copy_results_to_output.py`, `scripts/biologic_filesystem_section.R`.

## Dependencies

python >= 3.10, standard library only. Runs from the analysis session (a copy of ~0.1-1 GB; no tool runs over data).
The Report step runs in the website module's container (R, DBI/RMySQL, jsonlite) as a Slurm job.

## Gotchas

- The outputs folders list as `d---------`: access is controlled by inherited GPFS/NFSv4 ACLs, not by the mode bits.
  Do not `chmod` the lab, scientist, analyst or project folders - only the copied content gets 755/644.
- A lab folder with a trailing non-breaking blank (`'<lab folder>\xa0'`) can exist beside the real one; it looks
  identical in `ls`. Never write into a variant; the script reports it.
- Some lab folders do not follow the lab-name + initial rule; check the dry-run list and use `--lab-folder`.
- Never delete in the outputs folder; an earlier delivery is renamed, and cleaning up is the lab's or the analyst's
  decision.
- Copy only after the books passed their post-render checks; the outputs folder is what the lab archives.
- The delivery must contain `analysis_report/<book>/report_tables/<id>.result.table.xlsx` (the Excel result table
  of all genes, built by `bulkRNAseq-main-build-biologic-website`). Check it is there in `html_local/` before copying.

## Safety

### Checklist

- [ ] Books rendered and checked; `html_local/` is the version to deliver.
- [ ] Dry run shown; variant spellings reported to the analyst; no level created under a variant.
- [ ] Only missing levels created; no `chmod` above `analysis_report/`.
- [ ] Manifest: identical file list and sizes, no permission exceptions.
- [ ] Lab-side path verified (`lab_path_verified: true`) before it is quoted.
- [ ] Report section written once (STEP=report_filesystem), logged with undo.
- [ ] Delivery path, lab-side path and manifest path reported.

## Agent Boundary

The agent runs the dry run, reports the variants, asks when a level exists only under a variant spelling, then runs
the copy and reports the manifest. The script decides nothing about variants on its own beyond stopping.

## Integration with Bio Orchestrator

Trigger: final delivery of a bulk RNA-seq project. Runs after `bulkRNAseq-main-analysis-report-book` (books rendered
and checked) and usually after `bulkRNAseq-main-build-biologic-website` and
`bulkRNAseq-publish-powerpoint-presentation-on-biologic`. Reads the metadata JSON written by
`bulkRNAseq-main-create-design-file` (add `lab_head` there if it is missing). The Report step uses
`biologic_operational.R` of `bulkRNAseq-main-build-biologic-website` (`bl_report_set_section`).

## Maintenance

Review when the outputs root or the BABS folder convention changes. Staleness signal: the dry run reports a variant
for a level that should match exactly, or the outputs root is not writable.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

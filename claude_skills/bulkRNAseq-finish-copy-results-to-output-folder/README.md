# bulkRNAseq-finish-copy-results-to-output-folder

Final delivery step of a bulk RNA-seq project: the rendered report books (`html_local/`) are copied to the lab's
BABS outputs folder as `analysis_report/`.

```text
/nemo/stp/babs/outputs/<lab name + lab-head initial>/<scientist first.last>/<analyst first.last>/<project folder>/analysis_report/
```

```bash
python scripts/copy_results_to_output.py --project <project> --metadata <project>/scripts/<repo>/design/<id>.metadata.json --dry-run
python scripts/copy_results_to_output.py --project <project> --metadata <project>/scripts/<repo>/design/<id>.metadata.json
```

- Every path level is looked up first; variant spellings (case, `-`/`.`, blanks incl. non-breaking ones) are
  reported, and the script stops if only a variant exists.
- Only missing levels are created (they inherit the lab ACL; no `chmod` on them).
- An earlier `analysis_report/` is renamed `outdated_analysis_report_<date>`; nothing is deleted.
- Copied content: folders 755, files 644. Manifest: `<project>/workdir/output_delivery/`.

Metadata fields used: `labname`, `lab_head`, `scientist`, `analyst` (`design/<id>.metadata.json`).

Lab-side path (quoted in the bioLOGIC Report text, `STEP=report_filesystem`):
`/nemo/lab/<lab folder>/data/STPs/babs/inputs/<scientist>/<analyst>/<project>/analysis_report` - the lab's `inputs`
links to its BABS outputs folder; the script verifies that this path resolves to the delivery (`--verify-only`
re-checks without copying).

# bulkRNAseq-prep-create-design-file-from-GEO

Builds the base design sheet and the answers file of `bulkRNAseq-main-create-design-file` from a public GEO series.

- Parses the GEO family SOFT. If the accession is a SuperSeries, the script lists its SubSeries and stops so the analyst can choose one.
- Joins the ENA run accessions and proposes clean `f_` factors from the characteristics that vary across samples. No name or level starts with a digit.
- Merges a prior in-house design file by sample title, bringing in LIMS ids, `comp_`/`LRT_` columns and hex colours.
- Verifies the contrasts, or proposes them when none exist.
- `propose` prints a REVIEW table and writes nothing final. `emit --confirmed` writes:
  - `base.data.txt`, `<id>.answers.json` (ASK where GEO cannot know) and `<id>.geo_provenance.json`
  - `design.table.txt`, `model.table.txt` and `<id>.metadata.json`, made by calling the main module's `create_design_files.py` unchanged
  - the colour sheet and an nf-core samplesheet stub

```bash
python scripts/create_design_from_geo.py inspect --gse GSE140293 --cache workdir/geo_cache   # exit 2 = choose a SubSeries
python scripts/create_design_from_geo.py propose --curation design/<id>.geo_curation.json     # review only
python scripts/create_design_from_geo.py emit    --curation design/<id>.geo_curation.json --confirmed
```

Cluster first: this module only looks up metadata, so it runs in the sandbox. FASTQ download, alignment and DE run as Slurm jobs on NEMO.
Stdlib + pandas; uses `curl` for downloads. Template: `templates/geo_curation.json.template`. Worked example: `examples/` (GSE140291).

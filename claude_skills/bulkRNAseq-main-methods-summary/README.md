# bulkRNAseq-main-methods-summary

Generates the bioinformatics methods section of a bulk RNA-seq project as publication-ready prose.

Eleven independent modules - sequencing, alignment and quantification, QC, design, filtering and
normalisation, differential expression, likelihood-ratio tests, unsupervised analysis, enrichment,
software, data availability - each carrying a note on when it can be dropped. No module refers to
another, so an author deletes the ones their paper does not use and the remainder still reads as
continuous text.

Every version, threshold and count is read from the analysis records at render time rather than typed,
so the text cannot drift from the results it describes. Output is the report chapter plus
`report_tables/<project_id>.methods.md`.

`templates/13_methods.qmd` is the working chapter. See `SKILL.md` for the module list and the rules the
text must follow - in particular: no internal paths in manuscript text, and no claim about wet-lab work
the analysis has no record of.

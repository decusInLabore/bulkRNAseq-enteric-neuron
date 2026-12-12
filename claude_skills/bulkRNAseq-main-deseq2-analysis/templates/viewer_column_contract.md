# bioLOGIC viewer column contract

Read from the live tables of an already uploaded project in a lab database (`<lab>_data`) on
clvd1-db-u-p-31.thecrick.org port 6008 on 2026-12-01. These names are what the viewer parses; a near-miss
name silently disables the interactive display that depends on it.

## <project_id>_bulk_rna_seq_table  (one row per gene)

| column | meaning |
|---|---|
| `row_id` | running integer, 1..n |
| `<primaryAlignmentGeneID>` | the gene id column, named after the id type itself, e.g. `ENSMUSG` |
| `mgi_symbol`, `hgnc_symbol` | gene symbols; the mouse symbol is the display name |
| `strand`, `chromosome_name`, `start_position`, `end_position`, `gene_type`, `gene_description` | gene annotation |
| `contrast_<n>_logFC_<comparison>` | shrunken log2 fold change of DGE comparison n |
| `contrast_<n>_stat_<comparison>` | Wald statistic |
| `contrast_<n>_padj_<comparison>` | BH-adjusted p-value |
| `contrast_<n>_lg10p_<comparison>` | -log10 of the adjusted p-value, **unsigned** (>= 0; padj 0 -> smallest positive double). The viewer's volcano plot uses it as the y axis; a signed value folds the left arm below zero |
| `contrast_<n>_lg2BaseMean_<comparison>` | log2 of the DESeq2 base mean for that comparison |
| `contrast_L_padj_<LRT_name>` | LRT adjusted p-value |
| `contrast_L_lg10p_<LRT_name>` | -log10 adjusted p-value of the LRT |
| `contrast_L_lg2BaseMean_<LRT_name>` | log2 base mean of the LRT fit |
| `contrast_P_PCA_estimatePCA<k>` | gene loading on PC k |
| `contrast_P_padj_PCA<k>`, `contrast_P_lg10p_PCA<k>` (unsigned), `p_value_PCA<k>`, `intercept_PCA<k>`, `r2_PCA<k>` | per-gene PC regression |
| `norm_counts_<sample_id>` | normalised count per sample, one column per sample |
| `DEseq2NormalizedReadCounts_<sample_id>` | the same values under the viewer's long name |
| `lg2_avg_<sample_id>` | analysis table: log2(normalised count + 1) per sample. The bioLOGIC upload replaces it with the row-averaged heatmap value (lg2.row.avg, ±4) - skill `bulkRNAseq-main-build-biologic-website`, never upload this raw value |
| `avgCountsPerGenePerSample`, `CoVar`, `CoVarOrder`, `aboveCutOff`, `DEseq2RV` | expression and variability summaries |
| `logFC_cut_off`, `count_cut_off` | the thresholds the report used |
| `cluster_order`, `cluster_id` | heatmap row order and cluster membership |
| `row_names` | row name column the upload requires |

`<comparison>` is the `comparison` value of model.table.txt (e.g. `ColPos_vs_ColNeg`), `<n>` its position,
and `<sample_id>` the design table's `sample.id` written with underscores.

## <project_id>_designTable
`sampleID`, `sample_id`, `sample_group`, `dataseries`, `f_<factor>`, `LRT_<factor>`, `comp_<n>`,
`sample_group_color`, `dataseries_color`, `row_names` - note the viewer uses underscores, not the dots of the
design table.

## <project_id>_PCA
`sample_id`, `sample_group`, `PC1` .. `PCn` - one row per sample.

## <project_id>_cat_reference_db_table
`cat_name`, `cat_id`, `cat_item_size`, `comments_1`, `cat_group`, `cat_count`, `cat_weight`, `cat_views`,
`row_names` - the per-project copy of the categories used, and the source of every working category link.

## Link patterns

| target | URL |
|---|---|
| gene view | `https://biologic.crick.ac.uk/<project_id>/gene-view?gene=<gene symbol>` |
| category view | `https://biologic.crick.ac.uk/<project_id>/category-view/<cat_id>` |
| scatterplot | `https://biologic.crick.ac.uk/<project_id>/scatterplot?x_axis=<col>&y_axis=<col>` |
| PCA | `https://biologic.crick.ac.uk/<project_id>/pca?x_axis=PC1&y_axis=PC2` |

Every axis named in a scatterplot link must be a column of the bulk_rna_seq_table above, spelled identically.

## Link conventions verified 2026-12-02

Checked by requesting each shape against an already uploaded project:

| shape | result |
|---|---|
| `/<project>/category-view/<cat_id>` | HTTP 200 |
| `/<project>/pca?x_axis=PC1&y_axis=PC2` | HTTP 200 |
| `/<project>/scatterplot?x_axis=<col>&y_axis=<col>` | HTTP 200 |
| `/<project>/gene-view?gene=<symbol>` | HTTP 200 |
| `/<project>/gene-view/<symbol>` | **HTTP 404 - do not use** |

A link into a project that has not been uploaded returns 404 or 500 regardless of its shape, so a link to
a project not yet uploaded (e.g. GSE140291) can be checked for its shape today but not for resolution until the project is uploaded.

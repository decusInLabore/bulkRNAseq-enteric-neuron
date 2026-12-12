## biologic_result_table.R - the formatted Excel result table <id>.result.table.xlsx (+ .txt)
## (skill bulkRNAseq-main-build-biologic-website). Port of the BABS house function
## createAndFormatExcelOutputFiles (biologicSeqTools2), kept self-contained here so the layout and the formatting
## stay identical without loading the package:
##   rows    : every gene of the bioLOGIC main table (<id>_bulk_rna_seq_table) - nothing is filtered
##   columns : <symbol> (mgi_symbol | hgnc_symbol), <Ensembl id> (ENSMUSG | ENSG), gene_description, gene_type,
##             every contrast_* column in table order (Wald contrasts, contrast_L_ LRT, contrast_P_ PCA regression),
##             norm_counts_* (one per sample), raw_counts_* (if present), count_cut_off, CoVar,
##             then corCoef*, chromosome_name and (mouse) hgnc_symbol
##   names   : 'norm_counts_' removed (sample columns carry the sample name); 'contrast_<i>_' removed for the
##             Wald contrasts i = 1..number of comp_ columns of the design (contrast_L_ / contrast_P_ are kept)
##   workbook: one sheet '<id>_full_DGE_result_list' (cut to 30 characters), first row frozen, header row
##             white bold centred text on black (#000000); body unformatted, as in the house function
##   text    : the same table as tab-separated .txt (write.table defaults: quoted, no row names)
## Needs: data.table (rd() of biologic_tables.R), openxlsx.

bl_result_table <- function(cfg, main = NULL, out_dir = cfg$work_dir) {
  if (is.null(main)) main <- rd(file.path(cfg$out_dir, paste0(cfg$w$tables$main, ".tsv")))
  sym <- cfg$ids[1]; ens <- cfg$ids[2]
  outCols <- c(sym, ens, "gene_description", "gene_type",
               grep("contrast_", names(main), value = TRUE, fixed = TRUE),
               grep("norm_counts_", names(main), value = TRUE, fixed = TRUE),
               grep("raw_counts_", names(main), value = TRUE, fixed = TRUE),
               "count_cut_off", "CoVar")
  added <- c(grep("corCoef", names(main), value = TRUE, fixed = TRUE),
             grep("chromosome_name", names(main), value = TRUE, fixed = TRUE))
  if (sym != "hgnc_symbol") added <- c(added, "hgnc_symbol")
  outCols <- unique(c(outCols, added))
  outCols <- outCols[outCols %in% names(main)]
  df <- unique(main[, outCols])
  if (nrow(df) != nrow(main)) stop(sprintf("result table: %d rows after unique() but %d genes in the main table",
                                           nrow(df), nrow(main)))
  if (anyDuplicated(df[[ens]])) stop("result table: duplicated ", ens)
  names(df) <- gsub("norm_counts_", "", names(df), fixed = TRUE)
  design <- rd(file.path(cfg$design_dir, "design.table.txt"))
  n_comp <- length(grep("^comp_", names(design)))
  for (i in seq_len(n_comp)) names(df) <- sub(paste0("^contrast_", i, "_"), "", names(df))

  stem <- file.path(out_dir, paste0(cfg$project_id, ".result.table"))
  write.table(df, paste0(stem, ".txt"), row.names = FALSE, sep = "\t")
  wb <- openxlsx::createWorkbook()
  sheet <- substr(paste0(cfg$project_id, "_full_DGE_result_list"), 1, 30)
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::freezePane(wb, sheet, firstActiveRow = 2)
  hs1 <- openxlsx::createStyle(fontColour = "#ffffff", fgFill = "#000000", halign = "CENTER", textDecoration = "Bold")
  openxlsx::writeData(wb, 1, df, startRow = 1, startCol = 1, headerStyle = hs1)
  openxlsx::saveWorkbook(wb, paste0(stem, ".xlsx"), overwrite = TRUE)
  rep <- list(file = paste0(stem, ".xlsx"), sheet = sheet, genes = nrow(df), genes_main_table = nrow(main),
              columns = ncol(df), comparisons = n_comp, written = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"))
  writeLines(jsonlite::toJSON(rep, auto_unbox = TRUE, pretty = TRUE), paste0(stem, ".json"))
  message(sprintf("result table: %d genes x %d columns -> %s.xlsx (sheet %s)", nrow(df), ncol(df), stem, sheet))
  invisible(df)
}

## ---- Report text: download section for the result table ------------------------------------------------
## Marker format of bl_report_set_section (biologic_operational.R): exactly two <p>, data-section="result-table";
## inserted before "Gene-level views" (else at the end), replaced when different, left alone when up to date;
## previous Report text saved and the change logged with its undo. Only run after web_deploy.py has put
## html/report_tables/<id>.result.table.xlsx on the web folder.
bl_report_result_table_html <- function(cfg, info = NULL) {
  site <- sub("/$", "", cfg$w$site_url); pid <- cfg$project_id
  url <- sprintf("%s/mdata/%s/html/report_tables/%s.result.table.xlsx", site, pid, pid)
  n <- if (!is.null(info$genes)) format(info$genes, big.mark = ",") else "all"
  paste0('<p data-section="result-table"><strong>Excel result table</strong></p>',
         '<p>The complete differential expression result, one row per gene for all ', n, ' genes analysed, is ',
         'available as an Excel file: <a href="', url, '" download>', pid, '.result.table.xlsx</a>. For every ',
         'comparison it lists the mean expression (lg2BaseMean), the log2 fold change (logFC), the Wald statistic ',
         '(stat), the adjusted p-value (padj) and -log10 p (lg10p); then the likelihood-ratio tests (contrast_L_), ',
         'the association of each gene with the principal components (contrast_P_), the normalised counts of every ',
         'sample, and gene annotation. The same file is linked from the MA and volcano plot section of the ',
         'Main_Analysis tab.</p>')
}
bl_report_result_table <- function(cfg) {
  jf <- file.path(cfg$work_dir, paste0(cfg$project_id, ".result.table.json"))
  info <- if (file.exists(jf)) jsonlite::fromJSON(jf) else NULL
  web <- file.path(cfg$w$web_folder, "report_tables", paste0(cfg$project_id, ".result.table.xlsx"))
  if (!file.exists(web)) stop(web, " is not on the web folder - run web_deploy.py first")
  html <- bl_report_result_table_html(cfg, info)
  stopifnot(lengths(regmatches(html, gregexpr("<p", html, fixed = TRUE))) == 2)
  bl_report_set_section(cfg, "result-table", html, before = "<p><strong>Gene-level views</strong></p>")
}

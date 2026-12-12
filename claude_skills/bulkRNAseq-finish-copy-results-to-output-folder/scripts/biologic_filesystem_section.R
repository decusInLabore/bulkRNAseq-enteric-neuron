## biologic_filesystem_section.R - the "Report on the Crick file system" section of the bioLOGIC Report text
## (skill bulkRNAseq-finish-copy-results-to-output-folder). Needs biologic_operational.R of
## bulkRNAseq-main-build-biologic-website sourced first (bl_con, bl_log, bl_report_set_section).
##
## Input: the newest delivery manifest <project>/workdir/output_delivery/<project>.output_delivery.<stamp>.json
## written by copy_results_to_output.py. The section quotes `lab_path` (the lab's own view of the delivery,
## /nemo/lab/<lab>/data/STPs/babs/inputs/<scientist>/<analyst>/<project>/analysis_report) and is only written when
## the manifest says lab_path_verified = true and identical_file_list_and_sizes = true.
## Marker format of bl_report_set_section: '<p data-section="filesystem-copy"><strong>..</strong></p><p>..</p>';
## inserted before "Gene-level views" (else at the end), replaced when different, left alone when up to date;
## previous Report text saved and the change logged with its undo statement.

bl_latest_delivery_manifest <- function(project_dir) {
  f <- list.files(file.path(project_dir, "workdir", "output_delivery"), pattern = "\\.output_delivery\\..*\\.json$",
                  full.names = TRUE)
  if (!length(f)) stop("no delivery manifest in workdir/output_delivery - run copy_results_to_output.py first")
  jsonlite::fromJSON(sort(f, decreasing = TRUE)[1])
}

bl_report_filesystem_html <- function(man) {
  books <- list.dirs(man$target, recursive = FALSE, full.names = FALSE)
  books <- books[!grepl("^\\.", books)]
  paste0(
    '<p data-section="filesystem-copy"><strong>Report on the Crick file system</strong></p>',
    '<p>A copy of the complete analysis report (', paste(books, collapse = ", "), '; HTML pages with all figures ',
    'and download tables) is available to the lab on the Crick internal file system at ',
    '<code>', man$lab_path, '</code>. Open the <code>.html</code> file in each book folder in a web browser; ',
    'the copy does not need the bioLOGIC website.</p>')
}

bl_report_filesystem <- function(cfg, project_dir) {
  man <- bl_latest_delivery_manifest(project_dir)
  if (!isTRUE(man$lab_path_verified)) stop("lab path ", man$lab_path, " not verified in the delivery manifest")
  if (!isTRUE(man$identical_file_list_and_sizes)) stop("delivery manifest reports an incomplete copy")
  html <- bl_report_filesystem_html(man)
  stopifnot(lengths(regmatches(html, gregexpr("<p", html, fixed = TRUE))) == 2)
  bl_report_set_section(cfg, "filesystem-copy", html, before = "<p><strong>Gene-level views</strong></p>")
}

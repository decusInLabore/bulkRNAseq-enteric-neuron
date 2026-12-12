## biologic_tables.R - build every table a bulk RNA-seq bioLOGIC website needs, as files, with NO database
## access (skill bulkRNAseq-main-build-biologic-website). Upload is a separate step (biologic_upload.R).
## Inputs are the analysis records of the project (settings record, design + model tables, the DESeq2 gene
## table, VST matrix, PCA scores, count matrix, project GMT + category index). Nothing outside the project is
## read except institute references (Ensembl GTF, homologene file) and, for gene descriptions, the Ensembl
## REST API.
##   source("biologic_tables.R")
##   T <- bl_build_all(cfg)          # cfg: see bl_config() - returns a list of data frames + settings JSON
##   bl_write_all(T, out_dir)        # tsv files + settings.json + build_report.json
suppressMessages({library(data.table); library(jsonlite)})

## ---- configuration -----------------------------------------------------------------------------
## Species -> the two gene id columns the viewer expects (symbol column, alignment id column).
BL_ID_MAP <- list(mus_musculus = c("mgi_symbol", "ENSMUSG"), homo_sapiens = c("hgnc_symbol", "ENSG"))
BL_GROUP_NAMES <- c(mysigdb_h_hallmarks = "Hallmark Signatures", mysigdb_c2_1329_canonical_pathways = "Pathways",
                    mysigdb_c2_KEGG = "KEGG", mysigdb_c2_REACTOME = "Reactome", mysigdb_c2_biocarta = "BioCarta",
                    mysigdb_c5_BP = "GO-BP", mysigdb_c5_MF = "GO-MF", mysigdb_c5_CC = "GO-CC",
                    mysigdb_c3_TF_targets = "TF Targets")

bl_config <- function(settings_json, design_dir, work_dir, data_dir, html_dir, out_dir, gtf, homologene,
                      n_top = NULL, k_clusters = 10) {
  s <- fromJSON(settings_json, simplifyVector = TRUE)
  w <- s$biologic$website
  list(s = s, w = w, project_id = s$project_id, design_dir = design_dir, work_dir = work_dir,
       data_dir = data_dir, html_dir = html_dir, out_dir = out_dir, gtf = gtf, homologene = homologene,
       lab_name = sub(" Lab$", "", w$lab),
       species = s$project$species, ids = BL_ID_MAP[[s$project$species]],
       n_top = if (is.null(n_top)) s$exploratory$n_top_variable_genes else n_top,
       k_clusters = k_clusters, hm_cut = 4, padj = s$thresholds$padj,
       release = sub("release-", "", s$project$annotation_release))
}

rd <- function(p) as.data.frame(fread(p, sep = "\t", quote = "\"", check.names = FALSE, data.table = FALSE))

## ---- gene annotation ---------------------------------------------------------------------------
## chromosome, start, end, strand, biotype from the GTF used for the alignment; description and human
## description from Ensembl REST (cached); human ortholog from the homologene file.
bl_gtf_genes <- function(gtf) {
  g <- fread(cmd = sprintf("awk -F'\\t' '$3==\"gene\"' %s", shQuote(gtf)), sep = "\t", header = FALSE,
             select = c(1, 4, 5, 7, 9), col.names = c("chromosome_name", "start_position", "end_position", "strand", "attr"))
  g[, gene_id := sub('.*gene_id "([^"]+)".*', "\\1", attr)]
  g[, gene_type := ifelse(grepl("gene_biotype", attr), sub('.*gene_biotype "([^"]+)".*', "\\1", attr), "")]
  g[, strand := ifelse(strand == "+", 1L, -1L)]
  as.data.frame(g[, .(gene_id, chromosome_name, start_position, end_position, strand, gene_type)])
}

## Gene descriptions from the Ensembl REST API (POST /lookup/id, 1000 ids per request). REST is reachable from
## the Crick compute nodes; the BioMart archive of the annotation release is not (and answers intermittently
## with HTTP 500 elsewhere). REST serves the CURRENT Ensembl release - recorded in the cache and the build report.
## Human orthologs come from the homologene file (the house method). Only a complete result is cached.
bl_rest_descriptions <- function(gene_ids, cache, chunk = 1000, tries = 4) {
  if (file.exists(cache)) { a <- rd(cache); message("annotation from cache ", cache); return(a) }
  rel <- tryCatch(fromJSON(rawToChar(curl::curl_fetch_memory("https://rest.ensembl.org/info/data/?content-type=application/json")$content))$releases[1],
                  error = function(e) NA)
  out <- data.frame(gene_id = gene_ids, gene_description = "", source = "none")
  res <- tryCatch({
    for (ch in split(seq_along(gene_ids), ceiling(seq_along(gene_ids) / chunk))) {
      body <- toJSON(list(ids = gene_ids[ch]), auto_unbox = FALSE)
      got <- NULL
      for (k in seq_len(tries)) {
        h <- curl::new_handle(timeout = 300, post = TRUE, postfields = body)
        curl::handle_setheaders(h, "Content-Type" = "application/json", "Accept" = "application/json")
        r <- tryCatch(curl::curl_fetch_memory("https://rest.ensembl.org/lookup/id", handle = h), error = function(e) NULL)
        if (!is.null(r) && r$status_code == 200) { got <- fromJSON(rawToChar(r$content), simplifyVector = FALSE); break }
        Sys.sleep(5 * k)
      }
      if (is.null(got)) stop("REST lookup failed for a chunk")
      d <- vapply(gene_ids[ch], function(g) { x <- got[[g]]; if (is.null(x) || is.null(x$description)) "" else x$description }, "")
      out$gene_description[ch] <- d
      Sys.sleep(0.2)
    }
    out$source <- sprintf("Ensembl REST lookup/id, release %s", rel)
    fwrite(out, cache, sep = "\t"); out
  }, error = function(e) { message("Ensembl REST not usable (", conditionMessage(e), ") - descriptions left empty"); NULL })
  if (is.null(res)) out else res
}

bl_homologene <- function(symbols, homologene) {
  h <- fread(homologene, header = FALSE, sep = "\t", select = c(1, 2, 4), col.names = c("hid", "taxon", "sym"))
  hs <- unique(h[taxon == 9606, .(hid, hgnc = sym)]); mm <- unique(h[taxon == 10090, .(hid, mgi = sym)])
  x <- merge(mm, hs, by = "hid"); x <- x[!duplicated(mgi)]
  x$hgnc[match(symbols, x$mgi)]
}

## ---- heatmap values (lg2.row.avg) ------------------------------------------------------------
## The viewer's heatmaps (CategoryView, Create heat map) plot the lg2_avg_<sample> columns on a fixed colour
## scale (settings heatmap lower/upper limit, -3/+3). They must therefore be row-scaled, exactly as
## biologicSeqTools2::datatable.to.website.ptm(heatmap.preprocessing = "lg2.row.avg", hm.cut.off = 4) does:
##   row mean  = mean of the gene's NON-ZERO norm_counts (0 if none -> 0.001)
##   lg2_avg   = log2(norm_counts / row mean)      (0 above/below the gene's average expression)
##   +-Inf (a zero count) -> 0 ; NA -> 0 ; clipped to [-cut, cut]
## The analysis gene table (<id>.gene.table.tsv) keeps its own lg2_avg (log2(count + 1)); only the viewer
## table is transformed.
bl_lg2_row_avg <- function(tab, cut = 4) {
  nc <- grep("^norm_counts_", names(tab), value = TRUE)
  la <- sub("^norm_counts_", "lg2_avg_", nc)
  m  <- as.matrix(tab[, nc, drop = FALSE]); storage.mode(m) <- "double"
  rm <- apply(m, 1, function(x) { x <- x[!is.na(x) & x != 0]; if (length(x)) mean(x) else 0 })
  rm[rm == 0] <- 0.001
  l <- log2(m / rm)
  l[is.infinite(l) | is.na(l)] <- 0
  l[l >  cut] <-  cut
  l[l < -cut] <- -cut
  for (j in seq_along(la)) tab[[la[j]]] <- l[, j]   # existing columns keep their position
  tab
}

## ---- gene table (one row per gene; the viewer's main table) -------------------------------------
bl_gene_table <- function(cfg) {
  g <- rd(file.path(cfg$work_dir, sprintf("%s.gene.table.tsv", cfg$project_id)))
  id_sym <- cfg$ids[1]; id_aln <- cfg$ids[2]
  ann_gtf <- bl_gtf_genes(cfg$gtf)
  bm <- bl_rest_descriptions(g$gene_id, file.path(cfg$out_dir, "annotation_cache.tsv"))
  hg <- bl_homologene(g$gene_name, cfg$homologene)
  hgnc_source <- ifelse(!is.na(hg), "homologene", "none")
  hg[is.na(hg)] <- ""
  a <- ann_gtf[match(g$gene_id, ann_gtf$gene_id), -1]
  desc <- bm$gene_description[match(g$gene_id, bm$gene_id)]; desc[is.na(desc)] <- ""
  ## heatmap row order: top-n variable genes (CoVarOrder = rank of the VST row variance, as in the report),
  ## rows centred and scaled, Euclidean distance, Ward linkage (the methods of the report)
  v <- rd(file.path(cfg$work_dir, "vst.tsv"))
  top <- g$gene_id[!is.na(g$CoVarOrder) & g$CoVarOrder <= cfg$n_top]
  m <- as.matrix(v[match(top, v$gene_id), -(1:2)]); m <- t(scale(t(m)))
  hc <- hclust(dist(m), method = "ward.D2")
  ord <- integer(nrow(g)); ord[] <- NA; cid <- ord
  ord[match(top[hc$order], g$gene_id)] <- seq_along(top)
  cid[match(top, g$gene_id)] <- cutree(hc, k = cfg$k_clusters)
  g$row_names <- NULL
  out <- data.frame(row_id = seq_len(nrow(g)), check.names = FALSE)
  out[[id_aln]] <- g$gene_id; out[[id_sym]] <- g$gene_name
  out <- cbind(out, a, gene_description = desc, hgnc_symbol = hg,
               g[, setdiff(names(g), c("row_id", "gene_id", "gene_name")), drop = FALSE],
               cluster_order = ord, cluster_id = cid)
  ## volcano display rule (viewer table only; the analysis gene table and the report keep the true values):
  ## no p-value (padj NA: independent filtering / outliers) -> lg10p 0, and every gene with lg10p 0 gets logFC 0,
  ## so these genes sit at 0/0 in the volcano plot. padj stays NA here and becomes 1 at upload
  ## (bl_fill_na), so they never count as significant.
  for (lc in grep("^contrast_([0-9]+|L)_lg10p_", names(out), value = TRUE)) {
    out[[lc]][is.na(out[[lc]])] <- 0
    fc <- sub("_lg10p_", "_logFC_", lc)
    if (fc %in% names(out)) out[[fc]][out[[lc]] == 0] <- 0
  }
  attr(out, "volcano_zero_fill") <- vapply(grep("^contrast_[0-9]+_lg10p_", names(out), value = TRUE),
                                           function(lc) sum(out[[lc]] == 0), 1L)
  ## heatmap display rule (viewer table only): lg2_avg_<sample> = row-averaged log2 of the normalised counts
  out <- bl_lg2_row_avg(out, cut = cfg$hm_cut)
  attr(out, "heatmap_scaling") <- list(method = "lg2.row.avg", cut = cfg$hm_cut)
  ## the viewer draws volcano plots as x = logFC, y = lg10p: lg10p must be unsigned
  l10 <- grep("_lg10p_", names(out), value = TRUE)
  neg <- l10[vapply(l10, function(cc) any(out[[cc]] < 0, na.rm = TRUE), TRUE)]
  if (length(neg)) stop("signed lg10p columns (fix the DE step, do not patch here): ", paste(neg, collapse = ", "))
  attr(out, "hgnc_source") <- table(hgnc_source)
  attr(out, "annotation_source") <- unique(bm$source)
  out
}

## ---- design, PCA, counts -----------------------------------------------------------------------
bl_design_table <- function(cfg) {
  d <- rd(file.path(cfg$design_dir, "design.table.txt"))
  keep <- c("sampleID", "sample.id", "sample.group", "dataseries", grep("^(f_|LRT_|comp_)", names(d), value = TRUE),
            grep("_color$", names(d), value = TRUE))
  d <- unique(d[, intersect(keep, names(d))]); names(d) <- gsub("\\.", "_", names(d)); d
}
bl_pca_table <- function(cfg, design) {
  p <- rd(file.path(cfg$work_dir, "pca_samples.tsv"))
  p$sample_group_colors <- design$sample_group_color[match(p$sample_id, design$sample_id)]
  p
}
bl_count_table <- function(cfg) {
  ct <- rd(file.path(cfg$data_dir, "rsem.count.txt"))
  names(ct)[1:2] <- c(cfg$ids[2], cfg$ids[1]); ct
}

## ---- category table (CategoryView) -------------------------------------------------------------
read_gmt <- function(p) { l <- strsplit(readLines(p), "\t"); setNames(lapply(l, `[`, -(1:2)), vapply(l, `[`, "", 1)) }
bl_cat_table <- function(cfg, gene_table, project_sets = NULL) {
  gmt <- read_gmt(file.path(cfg$work_dir, "categories", sprintf("%s.projectGmtFile.gmt", cfg$project_id)))
  idx <- rd(file.path(cfg$work_dir, "categories", sprintf("%s.category_index.tsv", cfg$project_id)))
  relevant <- gene_table[[cfg$ids[1]]][!is.na(gene_table$cluster_order)]
  lab_tab <- cfg$s$biologic$lab_categories_table
  grp <- ifelse(idx$collection %in% names(BL_GROUP_NAMES), BL_GROUP_NAMES[idx$collection], idx$collection)
  grp[idx$collection == lab_tab] <- cfg$w$lab        # e.g. "<Lab> Lab", as in the viewer
  size <- vapply(gmt[idx$cat_id], length, 1L)
  cnt <- vapply(gmt[idx$cat_id], function(x) sum(x %in% relevant), 1L)
  ct <- data.frame(cat_name = idx$cat_name, cat_id = idx$cat_id, cat_item_size = size,
                   comments_1 = paste0("category.description.php?cat_id=", idx$cat_id), cat_group = unname(grp),
                   cat_count = cnt, cat_weight = round(cnt / pmax(size, 1), 3), cat_views = 0L)
  if (!is.null(project_sets) && nrow(project_sets)) {
    ps <- data.frame(cat_name = project_sets$cat_name, cat_id = project_sets$cat_id,
                     cat_item_size = project_sets$n_genes,
                     comments_1 = paste0("category.description.php?cat_id=", project_sets$cat_id),
                     cat_group = "This project", cat_count = project_sets$cat_count,
                     cat_weight = round(project_sets$cat_count / pmax(project_sets$n_genes, 1), 3), cat_views = 0L)
    ct <- rbind(ps, ct[!ct$cat_id %in% ps$cat_id, ])
  }
  ct
}
`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a

## project categories (added to the lab categories table at upload, then listed under "This project")
bl_project_sets <- function(cfg, gene_table) {
  sym <- cfg$ids[1]; out <- list()
  out[[sprintf("Experiment_%s_%d_most_variable_genes", cfg$project_id, cfg$n_top)]] <-
    gene_table[[sym]][!is.na(gene_table$cluster_order)]
  for (col in grep("^contrast_([0-9]+|L)_padj_", names(gene_table), value = TRUE)) {
    sel <- !is.na(gene_table[[col]]) & gene_table[[col]] < cfg$padj
    out[[sprintf("Experiment_%s_%s_smaller_than_%s", cfg$project_id, col, gsub("\\.", "_", cfg$padj))]] <- gene_table[[sym]][sel]
  }
  out <- lapply(out, function(x) unique(x[x != "" & !is.na(x)]))
  out[vapply(out, length, 1L) > 0]
}

## ---- settings JSON (the website configuration; operational.settings.experiment_settings) -------
bl_settings_json <- function(cfg, gene_table, design) {
  T <- cfg$w$tables; nm <- names(gene_table)
  sid <- design$sample_id
  colsheet <- file.path(cfg$design_dir, "sample.name.and.group.colors.csv")
  scol <- if (file.exists(colsheet)) { cs <- read.csv(colsheet); cs$sampleColor[match(sid, cs$sampleName)] } else design$sample_group_color
  samples <- setNames(lapply(seq_along(sid), function(i) list(color = scol[i], name = sid[i])), paste0("norm_counts_", sid))
  rng <- function(col, lo0 = NULL) { x <- gene_table[[col]]; x <- x[is.finite(x)]
    lo <- if (is.null(lo0)) floor(min(x)) else lo0; hi <- ceiling(max(x)); c(lo, hi) }
  venn_cols <- c(grep("^contrast_[0-9]+_(logFC|padj)_", nm, value = TRUE), grep("^contrast_L_lg10p_", nm, value = TRUE))
  venn_sel <- setNames(lapply(venn_cols, function(c) {
    r <- if (grepl("_padj_", c)) c(0, 1) else if (grepl("_lg10p_", c)) rng(c, 0) else rng(c)
    list(name = sub("^contrast_[0-9L]+_", "", c), slider_min = r[1], slider_max = r[2], default_low = r[1], default_high = r[2]) }),
    venn_cols)
  pick <- function(p) grep(p, nm, value = TRUE)
  sc <- unique(c(pick("^contrast_[0-9]+_logFC_"), pick("^contrast_[0-9]+_lg10p_"), pick("^contrast_L_lg10p_"),
                 pick("^contrast_P_PCA_estimatePCA"), pick("^contrast_P_lg10p_PCA"), pick("^contrast_[0-9L]+_lg2BaseMean_")))
  sc_sel <- setNames(lapply(sc, function(c) list(name = sub("^contrast_[0-9LP]+_", "", c))), sc)
  js <- list(
    public_access = isTRUE(cfg$w$public_access),
    lab = list(name = cfg$lab_name),
    data_db_name = cfg$s$biologic$primDataDB,
    data_db = list(cat_table_name = T$categories),
    rnaseq_db_table = T$main,
    primary_gene_symbol = cfg$ids[1],
    heatmap = list(upper_limit = 3, lower_limit = -3, headline = cfg$s$display$heatmap_headline, pointer = "GeneSymbol:"),
    samples = samples,
    count_table = list(headline = cfg$s$display$count_table_headline, sidelabel = cfg$s$display$count_table_sidelabel),
    venn = list(experiments = as.list(paste0("lg2_avg_", sid)),
                table = list(col_name_start = 11, low_highlight = -1, high_highlight = 1), selection = venn_sel),
    pca = T$pca,
    scatterplot = list(`default-x` = pick("^contrast_1_logFC_")[1], `default-y` = pick("^contrast_1_lg10p_")[1], selection = sc_sel))
  toJSON(js, auto_unbox = TRUE, pretty = FALSE, digits = NA)
}

## ---- everything --------------------------------------------------------------------------------
bl_build_all <- function(cfg, project_cat_ids = NULL) {
  dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
  gene <- bl_gene_table(cfg); design <- bl_design_table(cfg)
  sets <- bl_project_sets(cfg, gene)
  relevant <- gene[[cfg$ids[1]]][!is.na(gene$cluster_order)]
  ps <- data.frame(cat_name = names(sets), n_genes = vapply(sets, length, 1L),
                   cat_count = vapply(sets, function(x) sum(x %in% relevant), 1L), stringsAsFactors = FALSE)
  ps$cat_id <- if (!is.null(project_cat_ids)) unname(project_cat_ids[ps$cat_name]) else NA_character_
  list(gene = gene, design = design, pca = bl_pca_table(cfg, design), counts = bl_count_table(cfg),
       categories = bl_cat_table(cfg, gene, if (all(!is.na(ps$cat_id))) ps else NULL),
       project_sets = sets, project_sets_table = ps, settings = bl_settings_json(cfg, gene, design))
}

bl_write_all <- function(T, cfg) {
  o <- cfg$out_dir; tb <- cfg$w$tables
  fwrite(T$gene, file.path(o, paste0(tb$main, ".tsv")), sep = "\t")
  fwrite(T$design, file.path(o, paste0(tb$design, ".tsv")), sep = "\t")
  fwrite(T$pca, file.path(o, paste0(tb$pca, ".tsv")), sep = "\t")
  fwrite(T$counts, file.path(o, paste0(tb$counts, ".tsv")), sep = "\t")
  fwrite(T$categories, file.path(o, paste0(tb$categories, ".tsv")), sep = "\t")
  fwrite(T$project_sets_table, file.path(o, "project_categories.tsv"), sep = "\t")
  writeLines(toJSON(T$project_sets, auto_unbox = FALSE), file.path(o, "project_categories_genes.json"))
  writeLines(T$settings, file.path(o, "settings.json"))
  rep <- list(date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
              rows = lapply(T[c("gene", "design", "pca", "counts", "categories")], nrow),
              cols = lapply(T[c("gene", "design", "pca", "counts", "categories")], ncol),
              max_colname = max(nchar(names(T$gene))),
              hgnc_source = as.list(attr(T$gene, "hgnc_source")), volcano_zero_fill = as.list(attr(T$gene, "volcano_zero_fill")), annotation_source = attr(T$gene, "annotation_source"),
              n_described = sum(T$gene$gene_description != ""), project_sets = as.list(T$project_sets_table$n_genes))
  writeLines(toJSON(rep, auto_unbox = TRUE, pretty = TRUE), file.path(o, "build_report.json"))
  invisible(rep)
}

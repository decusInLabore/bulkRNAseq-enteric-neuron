## tf_activity.R - TF activity driver (skill bulkRNAseq-programs-CollecTRI-DoRothEA). Runs inside the project
## container as a Slurm job (scripts/run_tf_activity.sh); reads the cached resources only (never fetches).
##   CollecTRI (primary) and DoRothEA A-C (robustness check), signed regulons (mor +1 / -1), decoupleR ulm,
##   minsize, contrast level (DESeq2 Wald stat of every Wald comparison) and sample level (gene-centred VST),
##   BH within each column; UniProt accessions translated with the Ensembl map of the counts' release;
##   own-mRNA check of every TF; target tables of the top TFs and the TFs of interest.
## Environment (set by the runner): TFA_PROJECT TFA_PROJECT_ID TFA_REPO TFA_BOOK TFA_DE_BOOK TFA_ORGANISM
##   TFA_DOROTHEA_LEVELS (e.g. ABC) TFA_MINSIZE TFA_PADJ TFA_ENSEMBL_RELEASE TFA_N_TOP_TARGETS TFA_TFS_OF_INTEREST
##   (colon-separated) TFA_N_SAMPLE_HEATMAP TFA_SLURM_JOB
## Writes workdir/<book>/tf_activity/ (see SKILL.md Output Structure).

t0 <- Sys.time()
ev <- function(k, d = NA) { v <- Sys.getenv(k); if (nzchar(v)) v else d }
PROJECT  <- ev("TFA_PROJECT"); PROJECT_ID <- ev("TFA_PROJECT_ID"); REPO <- ev("TFA_REPO")
BOOK     <- ev("TFA_BOOK"); DE_BOOK <- ev("TFA_DE_BOOK", "01_main_analysis")
ORGANISM <- ev("TFA_ORGANISM", "mouse")
DLEV     <- strsplit(ev("TFA_DOROTHEA_LEVELS", "ABC"), "")[[1]]
MINSIZE  <- as.integer(ev("TFA_MINSIZE", "5"))
PADJ     <- as.numeric(ev("TFA_PADJ", "0.05"))
ENS_REL  <- ev("TFA_ENSEMBL_RELEASE", NA)
N_TOP_T  <- as.integer(ev("TFA_N_TOP_TARGETS", "6"))
TF_OI    <- strsplit(ev("TFA_TFS_OF_INTEREST", ""), ":")[[1]]; TF_OI <- TF_OI[nzchar(TF_OI)]
N_SHM    <- as.integer(ev("TFA_N_SAMPLE_HEATMAP", "50"))
stopifnot(!is.na(PROJECT), !is.na(PROJECT_ID), !is.na(REPO), !is.na(BOOK))

MOD     <- file.path(PROJECT, "scripts", REPO, "analysis", BOOK)
DESIGN  <- file.path(PROJECT, "scripts", REPO, "design")
WORK    <- file.path(PROJECT, "workdir", BOOK)
RES_DIR <- file.path(WORK, "resources")
OUT     <- file.path(WORK, "tf_activity"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DE_DIR  <- file.path(PROJECT, "workdir", DE_BOOK)

suppressPackageStartupMessages({ library(dplyr); library(data.table); library(jsonlite) })
source(file.path(MOD, "R", "decoupler_helpers.R"))
source(file.path(MOD, "R", "tf_activity_helpers.R"))
wt <- function(d, f) data.table::fwrite(d, file.path(OUT, f), sep = "\t", na = "NA", quote = FALSE)

## ---- design ----------------------------------------------------------------------------------------------
dfDesign <- read.delim(file.path(DESIGN, "design.table.txt"), stringsAsFactors = FALSE)
dfModel  <- read.delim(file.path(DESIGN, "model.table.txt"), stringsAsFactors = FALSE)
dge_rows <- dfModel[dfModel$type == "DGE" & dfModel$test == "Wald", ]          # no LRTs
comps    <- setNames(dge_rows$comparison, dge_rows$comparisonID)              # comparisonID -> name
samples  <- dfDesign$sample.id
message(sprintf("%d Wald comparisons, %d samples", length(comps), length(samples)))

## ---- annotation, UniProt map, regulons -------------------------------------------------------------------
annot <- data.table::fread(file.path(PROJECT, "data", "rsem.count.txt"), select = c("gene_id", "gene_name"),
                           showProgress = FALSE)
annot <- unique(as.data.frame(annot)); ann_sym <- unique(annot$gene_name[!is.na(annot$gene_name) & nzchar(annot$gene_name)])
map_file <- file.path(RES_DIR, sprintf("ensembl_%s_%s_uniprot.tsv.gz", ENS_REL, ORGANISM))
umap <- NULL
if (!is.na(ENS_REL)) {
  if (!file.exists(map_file)) stop("UniProt map missing: ", map_file, " - run the fetch_uniprot_map job first")
  umap <- tf_read_uniprot_map(map_file, annot)
  message(sprintf("UniProt map: %d accessions (%s)", nrow(umap), paste(names(table(umap$status)), table(umap$status), collapse = ", ")))
}
specs <- dcp_resource_specs(ORGANISM, dorothea_levels = DLEV)[c("collectri", "dorothea")]
raw   <- dcp_get_resources(RES_DIR, specs, mode = "cache")                     # cache only - never fetches
reg   <- lapply(names(specs), function(nm) tf_prepare_regulon(raw[[nm]], umap, ann_sym, specs[[nm]]$weight_col))
names(reg) <- names(specs)
nets  <- lapply(reg, `[[`, "net")
wt(do.call(rbind, lapply(names(reg), function(nm) {
  cl <- as.data.frame(t(reg[[nm]]$clean_log)); names(cl) <- paste0("clean_", names(cl))   # after translation
  if (is.null(reg[[nm]]$translate_log)) cbind(resource = nm, cl) else cbind(resource = nm, reg[[nm]]$translate_log, cl)
})), "regulon_preparation_log.tsv")
if (!is.null(umap)) wt(do.call(rbind, lapply(names(reg), function(nm) cbind(resource = nm, reg[[nm]]$translations))),
                       "uniprot_translations.tsv")
for (nm in names(nets)) wt(nets[[nm]], sprintf("%s_%s_network_used.tsv", nm, ORGANISM))

## ---- inputs ------------------------------------------------------------------------------------------------
sm <- dcp_stat_matrix(file.path(DE_DIR, "dge"), PROJECT_ID, names(comps))
vs <- dcp_vst_centred(file.path(DE_DIR, "vst.tsv"), samples)
universe <- rownames(vs$mat)
vlog <- vs$log; vlog$n_stat_not_finite <- NA
wt(rbind(sm$log, vlog[, names(sm$log)]), "input_gene_log.tsv")
de_list <- tf_read_de(file.path(DE_DIR, "dge"), PROJECT_ID, names(comps))

## ---- coverage after translation ------------------------------------------------------------------------
cov <- do.call(rbind, lapply(names(nets), function(nm) cbind(resource = nm, dcp_coverage(nets[[nm]], universe, ann_sym, MINSIZE))))
wt(cov, "regulon_coverage.tsv")

## ---- activity: ulm, column by column, BH within column -----------------------------------------------------
lab_c <- comps
run <- list(
  collectri_contrast = tf_annotate_long(dcp_run(sm$mat, nets$collectri, "ulm", MINSIZE), "CollecTRI", "contrast", lab_c, PADJ),
  dorothea_contrast  = tf_annotate_long(dcp_run(sm$mat, nets$dorothea, "ulm", MINSIZE), "DoRothEA", "contrast", lab_c, PADJ),
  collectri_sample   = tf_annotate_long(dcp_run(vs$mat, nets$collectri, "ulm", MINSIZE), "CollecTRI", "sample", NULL, PADJ),
  dorothea_sample    = tf_annotate_long(dcp_run(vs$mat, nets$dorothea, "ulm", MINSIZE), "DoRothEA", "sample", NULL, PADJ))
for (k in names(run)) {
  r <- run[[k]]
  ## gene-view links are added in the book (viewer URL from the settings record)
  wt(r[order(match(r$condition, unique(r$condition)), r$padj, -abs(r$score)), ], sprintf("%s_ulm_long.tsv", k))
  for (v in c("score", "padj")) {
    w <- dcp_wide(r, "ulm", v)
    wt(data.frame(source = rownames(w), w, check.names = FALSE), sprintf("%s_ulm_%s_wide.tsv", k, v))
  }
}

## ---- significant TFs per comparison / sample ------------------------------------------------------------------
sig_counts <- do.call(rbind, lapply(names(run), function(k) {
  r <- run[[k]]
  r %>% group_by(resource, level, condition, label) %>%
    summarise(n_tfs_scored = n(), n_significant = sum(significant), n_higher = sum(direction == "higher"),
              n_lower = sum(direction == "lower"), .groups = "drop") %>% as.data.frame()
}))
sig_counts <- sig_counts[order(sig_counts$resource, sig_counts$level, match(sig_counts$condition, c(names(comps), samples))), ]
wt(sig_counts, "significant_tf_counts.tsv")

## ---- DoRothEA robustness ---------------------------------------------------------------------------------------
agr_c <- tf_agreement(run$collectri_contrast, run$dorothea_contrast, PADJ); agr_c$label <- comps[agr_c$condition]
agr_s <- tf_agreement(run$collectri_sample, run$dorothea_sample, PADJ)
wt(agr_c, "collectri_vs_dorothea_contrast.tsv"); wt(agr_s, "collectri_vs_dorothea_sample.tsv")
pair_c <- do.call(rbind, lapply(names(comps), function(cc) cbind(condition = cc, tf_merge_resources(run$collectri_contrast, run$dorothea_contrast, cc))))
wt(pair_c, "collectri_vs_dorothea_contrast_pairs.tsv")

## ---- TF own expression -------------------------------------------------------------------------------------------
own_c <- tf_own_expression(run$collectri_contrast, de_list, ann_sym, PADJ)
wt(own_c, "collectri_tf_own_expression_contrast.tsv")
sw <- dcp_wide(run$collectri_sample, "ulm", "score")
own_s <- tf_own_expression_samples(sw, vs$mat)
wt(own_s, "collectri_tf_own_expression_sample.tsv")

## ---- TF selections for figures ---------------------------------------------------------------------------------
cc <- run$collectri_contrast
sig_any <- sort(unique(cc$source[cc$significant]))
wt(data.frame(source = sig_any), "collectri_tfs_significant_any_comparison.tsv")
## sample heatmaps: of the TFs significant in >= 1 comparison, the N_SHM with the largest variance of sample scores
v <- apply(sw[intersect(sig_any, rownames(sw)), , drop = FALSE], 1, stats::var)
shm <- names(sort(v, decreasing = TRUE))[seq_len(min(N_SHM, length(v)))]
wt(data.frame(source = shm, sample_score_variance = unname(v[shm])), "collectri_tfs_sample_heatmap.tsv")
## target plots: top N_TOP_T significant TFs per comparison by |score| + TFs of interest (all comparisons)
sel <- do.call(rbind, lapply(names(comps), function(cid) {
  x <- cc[cc$condition == cid & cc$significant, ]; x <- utils::head(x[order(-abs(x$score)), ], N_TOP_T)
  if (nrow(x)) data.frame(condition = cid, source = x$source, why = "top significant", stringsAsFactors = FALSE)
}))
oi_status <- do.call(rbind, lapply(TF_OI, function(tf) {
  do.call(rbind, lapply(names(nets), function(nm) {
    tr <- reg[[nm]]$translations
    via <- if (!is.null(tr)) tr$accession[tr$column == "source" & tr$status == "mapped" & tr$gene_name %in% tf] else character()
    data.frame(tf = tf, resource = nm, in_raw_under_symbol = tf %in% raw[[nm]]$source,
               in_raw_via_accession = if (length(via)) paste(via, collapse = ";") else NA_character_,
               n_targets_network = sum(nets[[nm]]$source == tf),
               n_targets_in_universe = sum(unique(nets[[nm]]$target[nets[[nm]]$source == tf]) %in% universe),
               scored_contrast = tf %in% run[[paste0(nm, "_contrast")]]$source, stringsAsFactors = FALSE)
  }))
}))
if (!is.null(oi_status)) wt(oi_status, "tfs_of_interest_status.tsv")
oi <- TF_OI[TF_OI %in% cc$source]
if (length(oi)) sel <- rbind(sel, expand.grid(condition = names(comps), source = oi, why = "TF of interest", stringsAsFactors = FALSE))
sel <- sel[!duplicated(sel[, c("condition", "source")]), ]
wt(sel, "collectri_target_plot_selection.tsv")
tt <- do.call(rbind, lapply(seq_len(nrow(sel)), function(i) tf_target_table(nets$collectri, de_list, sel$source[i], sel$condition[i])))
wt(tt, "collectri_target_tables.tsv")
## the same TFs of interest in DoRothEA, if present
oid <- TF_OI[TF_OI %in% run$dorothea_contrast$source]
if (length(oid)) wt(do.call(rbind, lapply(oid, function(tf) do.call(rbind, lapply(names(comps), function(cid)
  tf_target_table(nets$dorothea, de_list, tf, cid))))), "dorothea_target_tables_tfs_of_interest.tsv")

## ---- parameters + session --------------------------------------------------------------------------------------
pv <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
params <- list(written = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), slurm_job = ev("TFA_SLURM_JOB", NA),
               organism = ORGANISM, method = "ulm", minsize = MINSIZE, padj = PADJ, multiple_testing = "BH within each input column",
               dorothea_levels = DLEV, ensembl_release_uniprot_map = ENS_REL,
               uniprot_map_md5 = if (file.exists(map_file)) unname(tools::md5sum(map_file)) else NA,
               resources_md5 = lapply(specs, function(s) unname(tools::md5sum(file.path(RES_DIR, s$file)))),
               comparisons = as.list(comps), n_samples = length(samples), n_universe = length(universe),
               n_top_targets = N_TOP_T, tfs_of_interest = TF_OI, n_sample_heatmap = N_SHM,
               n_tfs_scored_contrast = c(collectri = length(unique(run$collectri_contrast$source)),
                                         dorothea = length(unique(run$dorothea_contrast$source))),
               n_tfs_significant_any = length(sig_any),
               software = list(R = R.version.string, decoupleR = pv("decoupleR"), OmnipathR = pv("OmnipathR")),
               runtime_sec = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
jsonlite::write_json(params, file.path(OUT, "tf_activity_parameters.json"), auto_unbox = TRUE, pretty = TRUE, na = "null")
writeLines(capture.output(sessionInfo()), file.path(OUT, "tf_activity_sessionInfo.txt"))

## ---- console summary ------------------------------------------------------------------------------------------------
print(reg$collectri$translate_log); print(reg$dorothea$translate_log)
print(sig_counts[sig_counts$level == "contrast", c("resource", "condition", "label", "n_tfs_scored", "n_significant", "n_higher", "n_lower")], row.names = FALSE)
print(agr_c[, c("condition", "n_shared_tfs", "spearman_rho", "frac_same_sign", "n_sig_collectri_shared", "both_sig_same_direction", "both_sig_opposite", "frac_collectri_sig_confirmed")], row.names = FALSE)
if (!is.null(oi_status)) print(oi_status, row.names = FALSE)
message("TF ACTIVITY OK")

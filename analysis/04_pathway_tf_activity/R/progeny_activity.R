## progeny_activity.R - PROGENy pathway activity on bulk RNA-seq results (skill bulkRNAseq-programs-PROGENy-signaling).
## Runs inside the project container as a Slurm job (runner scripts/run_progeny_activity.sh); never in the sandbox.
## Reads the cached PROGENy resource (cache mode - never fetches), the DESeq2 Wald statistic of every Wald comparison
## (no LRTs) and the gene-centred VST of all samples; scores the 14 pathways with mlm (primary) and ulm (check),
## BH within each column and method; writes long + wide tables, method agreement, significance summary, footprint
## genes of the top pathways of the key comparisons, figures and a parameter record into workdir/<book>/progeny/.
## Environment (set by the runner): PRG_PROJECT PRG_PROJECT_ID PRG_REPO PRG_BOOK PRG_DE_BOOK PRG_ORGANISM PRG_TOP
##   PRG_MINSIZE PRG_KEY_COMPS (colon-separated comparisonIDs) PRG_N_TOP (pathways per key comparison) PRG_SLURM_JOB

t0 <- Sys.time()
ev <- function(k, d = NA) { v <- Sys.getenv(k); if (nzchar(v)) v else d }
PROJECT <- ev("PRG_PROJECT"); PID <- ev("PRG_PROJECT_ID"); REPO <- ev("PRG_REPO"); BOOK <- ev("PRG_BOOK")
DE_BOOK <- ev("PRG_DE_BOOK"); ORG <- ev("PRG_ORGANISM", "mouse"); TOP <- as.integer(ev("PRG_TOP", "500"))
MINSIZE <- as.integer(ev("PRG_MINSIZE", "5")); NTOP <- as.integer(ev("PRG_N_TOP", "2"))
KEY <- strsplit(ev("PRG_KEY_COMPS", ""), ":")[[1]]; KEY <- KEY[nzchar(KEY)]
stopifnot(!is.na(PROJECT), dir.exists(PROJECT))
MOD    <- file.path(PROJECT, "scripts", REPO, "analysis", BOOK)
DESIGN <- file.path(PROJECT, "scripts", REPO, "design")
RES    <- file.path(PROJECT, "workdir", BOOK, "resources")
DE     <- file.path(PROJECT, "workdir", DE_BOOK)
OUT    <- file.path(PROJECT, "workdir", BOOK, "progeny"); FIG <- file.path(OUT, "figures")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(decoupleR) })
source(file.path(MOD, "R", "decoupler_helpers.R"))
source(file.path(MOD, "figure_style.R"))
source(file.path(MOD, "R", "progeny_plots.R"))
wt <- function(d, f) utils::write.table(d, file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

## ---- design ------------------------------------------------------------------------------------
settings <- jsonlite::read_json(file.path(DESIGN, paste0(PID, ".analysis.settings.json")), simplifyVector = TRUE)
PADJ <- as.numeric(settings$thresholds$padj); stopifnot(is.finite(PADJ))
dfDesign <- read.delim(file.path(DESIGN, "design.table.txt"), stringsAsFactors = FALSE)
dfModel  <- read.delim(file.path(DESIGN, "model.table.txt"), stringsAsFactors = FALSE)
w <- dfModel[dfModel$type == "DGE" & dfModel$test == "Wald", ]          # Wald contrasts only - no LRTs
comps <- setNames(w$comparisonID, w$comparison)
stopifnot(all(KEY %in% comps))
samples <- dfDesign$sample.id
message(sprintf("comparisons: %d | samples: %d | padj < %s | key: %s", length(comps), length(samples), PADJ,
                paste(KEY, collapse = ",")))

## ---- resource (cache only) -----------------------------------------------------------------------
specs <- dcp_resource_specs(ORG, progeny_top = TOP)["progeny"]
res <- dcp_get_resources(RES, specs, mode = "cache")
cl <- dcp_clean_network(res$progeny, specs$progeny$weight_col)
net <- cl$net
print(cl$log)
miss <- setdiff(PROGENY_PATHWAYS, unique(net$source))
if (length(miss)) stop("PROGENy pathways missing from the cached resource: ", paste(miss, collapse = ", "))
prov <- jsonlite::read_json(file.path(RES, "resource_provenance.json"))
md5_now <- unname(tools::md5sum(file.path(RES, specs$progeny$file)))
if (!identical(md5_now, prov$resources$progeny$md5)) warning("cached PROGENy md5 differs from the provenance record")

## ---- inputs ------------------------------------------------------------------------------------
sm <- dcp_stat_matrix(file.path(DE, "dge"), PID, comps)
vs <- dcp_vst_centred(file.path(DE, "vst.tsv"), samples)
wt(rbind(transform(sm$log, n_stat_not_finite = n_stat_not_finite),
         data.frame(input = "vst_centred", n_rows = vs$log$n_rows, n_stat_not_finite = NA,
                    n_no_symbol = vs$log$n_no_symbol, n_duplicate_symbol_dropped = vs$log$n_duplicate_symbol_dropped,
                    n_genes = vs$log$n_genes)), "progeny_input_log.tsv")

## ---- activities --------------------------------------------------------------------------------
METHODS <- c("mlm", "ulm")
lc <- dcp_run(sm$mat, net, methods = METHODS, minsize = MINSIZE)
ls <- dcp_run(vs$mat, net, methods = METHODS, minsize = MINSIZE)
lc$comparison <- names(comps)[match(lc$condition, comps)]
lc$significant <- lc$padj < PADJ
lc$direction <- ifelse(lc$score > 0, "higher", "lower")
lc <- lc[order(lc$statistic, match(lc$condition, comps), -abs(lc$score)), ]
lc <- lc[, c("statistic", "condition", "comparison", "source", "score", "p_value", "padj", "significant",
             "direction", "n_genes_input", "n_targets_used")]
names(lc)[names(lc) == "statistic"] <- "method"; names(lc)[names(lc) == "condition"] <- "comparisonID"
names(lc)[names(lc) == "source"] <- "pathway"
d_s <- dfDesign[match(ls$condition, dfDesign$sample.id), ]
ls <- data.frame(method = ls$statistic, sample.id = ls$condition, sample.group = d_s$sample.group,
                 f_Facility = d_s$f_Facility, f_Tissue = d_s$f_Tissue, f_Fraction = d_s$f_Fraction,
                 pathway = ls$source, score = ls$score, p_value = ls$p_value, padj = ls$padj,
                 significant = ls$padj < PADJ, n_genes_input = ls$n_genes_input,
                 n_targets_used = ls$n_targets_used, stringsAsFactors = FALSE)
ls <- ls[order(ls$method, match(ls$sample.id, samples), ls$pathway), ]
stopifnot(all(table(lc$method, lc$comparisonID) == 14), all(table(ls$method, ls$sample.id) == 14))
wt(lc, "progeny_contrast_activity_long.tsv"); wt(ls, "progeny_sample_activity_long.tsv")

## wide tables: pathways x comparisons / samples, per method and value
for (m in METHODS) for (v in c("score", "p_value", "padj")) {
  a <- lc[lc$method == m, ]; x <- tapply(a[[v]], list(a$pathway, a$comparisonID), identity)[, comps, drop = FALSE]
  wt(data.frame(pathway = rownames(x), x, check.names = FALSE), sprintf("progeny_contrast_%s_%s.wide.tsv", m, v))
  b <- ls[ls$method == m, ]; y <- tapply(b[[v]], list(b$pathway, b$sample.id), identity)[, samples, drop = FALSE]
  wt(data.frame(pathway = rownames(y), y, check.names = FALSE), sprintf("progeny_sample_%s_%s.wide.tsv", m, v))
}

## ---- significance summary per comparison ----------------------------------------------------------
fmt_list <- function(a) { a <- a[a$significant, ]; a <- a[order(-abs(a$score)), ]
  if (!nrow(a)) "none" else paste(sprintf("%s (%s%.2f)", a$pathway, ifelse(a$score > 0, "+", ""), a$score), collapse = "; ") }
sig <- do.call(rbind, lapply(comps, function(cid) {
  a <- lc[lc$method == "mlm" & lc$comparisonID == cid, ]; u <- lc[lc$method == "ulm" & lc$comparisonID == cid, ]
  data.frame(comparisonID = cid, comparison = names(comps)[comps == cid], n_pathways_scored = nrow(a),
             n_sig_mlm = sum(a$significant), n_sig_mlm_higher = sum(a$significant & a$score > 0),
             n_sig_mlm_lower = sum(a$significant & a$score < 0), n_sig_ulm = sum(u$significant),
             sig_pathways_mlm = fmt_list(a), sig_pathways_ulm = fmt_list(u), stringsAsFactors = FALSE)
}))
wt(sig, "progeny_contrast_significance_summary.tsv")

## ---- mlm vs ulm agreement ----------------------------------------------------------------------
agree_one <- function(a, u, id) {
  u <- u[match(a$pathway, u$pathway), ]
  data.frame(input = id, n_pathways = nrow(a),
             spearman_rho = suppressWarnings(stats::cor(a$score, u$score, method = "spearman")),
             pearson_r = stats::cor(a$score, u$score),
             sign_agree = sum(sign(a$score) == sign(u$score)),
             n_sig_mlm = sum(a$significant), n_sig_ulm = sum(u$significant),
             n_sig_both_same_sign = sum(a$significant & u$significant & sign(a$score) == sign(u$score)),
             n_sig_both_opposite_sign = sum(a$significant & u$significant & sign(a$score) != sign(u$score)),
             n_sig_mlm_only = sum(a$significant & !u$significant),
             n_sig_ulm_only = sum(!a$significant & u$significant),
             n_sig_mlm_ulm_same_sign = sum(a$significant & sign(a$score) == sign(u$score)))
}
ag_c <- do.call(rbind, lapply(comps, function(cid) agree_one(lc[lc$method == "mlm" & lc$comparisonID == cid, ],
                                                             lc[lc$method == "ulm" & lc$comparisonID == cid, ], cid)))
ag_c$comparison <- names(comps)[match(ag_c$input, comps)]
ag_s <- do.call(rbind, lapply(samples, function(s) agree_one(ls[ls$method == "mlm" & ls$sample.id == s, ],
                                                             ls[ls$method == "ulm" & ls$sample.id == s, ], s)))
ag_s$comparison <- NA
tot <- function(a, lab) { d <- data.frame(input = lab, n_pathways = sum(a$n_pathways),
  spearman_rho = stats::median(a$spearman_rho), pearson_r = stats::median(a$pearson_r))
  for (k in setdiff(names(a), c("input", "comparison", "n_pathways", "spearman_rho", "pearson_r"))) d[[k]] <- sum(a[[k]])
  d$comparison <- NA; d }
agree <- rbind(cbind(level = "contrast", ag_c), cbind(level = "contrast", tot(ag_c, "ALL comparisons (rho, r: median)")),
               cbind(level = "sample", ag_s), cbind(level = "sample", tot(ag_s, "ALL samples (rho, r: median)")))
wt(agree, "progeny_method_agreement.tsv")

## ---- footprint genes of the top pathways of the key comparisons -----------------------------------
top <- do.call(rbind, lapply(KEY, function(cid) {
  a <- lc[lc$method == "mlm" & lc$comparisonID == cid, ]; a <- a[order(!a$significant, -abs(a$score)), ]
  head(transform(a, rank_in_comparison = seq_len(nrow(a))), NTOP)
}))
wt(top, "progeny_top_pathways_key_comparisons.tsv")
fp <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
  cid <- top$comparisonID[i]; pw <- top$pathway[i]
  x <- sm$mat[, cid]; x <- x[is.finite(x)]
  n <- net[net$source == pw & net$target %in% names(x), ]
  d <- data.frame(comparison = cid, comparison_name = top$comparison[i], pathway = pw, gene = n$target,
                  weight = n$mor, stat = unname(x[n$target]), stringsAsFactors = FALSE)
  d$contribution <- d$weight * d$stat
  d <- d[order(-abs(d$contribution)), ]; d$rank_abs_contribution <- seq_len(nrow(d)); d
}))
wt(fp, "progeny_footprint_genes_top_pathways.tsv")

## ---- figures (same functions as the book chapter) --------------------------------------------------
sv <- function(obj, base, w = 7, h = 6) {
  draw <- function() if (inherits(obj, "Heatmap") || inherits(obj, "HeatmapList"))
    ComplexHeatmap::draw(obj, heatmap_legend_side = "bottom", annotation_legend_side = "bottom") else print(obj)
  grDevices::pdf(file.path(FIG, paste0(base, ".pdf")), width = w, height = h); draw(); grDevices::dev.off()
  grDevices::png(file.path(FIG, paste0(base, ".png")), width = w, height = h, units = "in", res = 150); draw(); grDevices::dev.off()
}
long_plot <- transform(lc, statistic = method, condition = comparisonID, source = pathway)
for (m in METHODS) sv(prg_contrast_heatmap(long_plot, comps, m, PADJ), sprintf("progeny_contrast_heatmap_%s", m), 8, 8)
for (cid in comps) sv(prg_bar(long_plot, cid, names(comps)[comps == cid], padj_cut = PADJ),
                      sprintf("progeny_bar_%s", cid), 7.5, 5)
group_cols <- setNames(dfDesign$sample.group_color[!duplicated(dfDesign$sample.group)],
                       dfDesign$sample.group[!duplicated(dfDesign$sample.group)])
cols <- sample_colors(data.frame(sample_group = dfDesign$sample.group, sampleName = dfDesign$sample.id),
                      csv = file.path(DESIGN, "sample.name.and.group.colors.csv"), group_colors = as.list(group_cols),
                      update = FALSE)
wide_mlm <- read.delim(file.path(OUT, "progeny_sample_mlm_score.wide.tsv"), check.names = FALSE, row.names = 1)
subsets <- list(all = samples, neuron = dfDesign$sample.id[dfDesign$f_Fraction == "Neuronal"],
                glia = dfDesign$sample.id[dfDesign$f_Fraction == "NonNeuronal"])
stopifnot(length(subsets$neuron) == 16, length(subsets$glia) == 16)
for (k in names(subsets)) sv(prg_sample_heatmap(wide_mlm, cols, subsets[[k]], "mlm"),
                             sprintf("progeny_sample_heatmap_%s", k), if (k == "all") 12 else 8, 5.5)
for (i in seq_len(nrow(top))) sv(prg_footprint_scatter(fp, top$comparisonID[i], top$comparison[i], top$pathway[i],
                                                       score = top$score[i], padj = top$padj[i]),
                                 sprintf("progeny_footprint_%s_%s", top$comparisonID[i], top$pathway[i]), 7, 6)

## ---- parameters + console summary ---------------------------------------------------------------
jsonlite::write_json(list(
  written = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), slurm_job = ev("PRG_SLURM_JOB"),
  resource = list(file = specs$progeny$file, md5 = md5_now, call = specs$progeny$call, organism = ORG, top = TOP,
                  clean_log = as.list(cl$log)),
  methods = list(primary = "mlm", check = "ulm"), minsize = MINSIZE, padj_threshold = PADJ,
  multiple_testing = "BH within each input column (comparison or sample) and method",
  inputs = list(contrast = "DESeq2 Wald statistic (stat), all tested genes, no pre-filter",
                comparisons = as.list(comps), sample = "VST centred per gene (row mean subtracted), all samples",
                n_samples = length(samples), duplicate_symbols = "highest baseMean / VST mean kept"),
  key_comparisons = KEY, n_top_pathways_per_key_comparison = NTOP,
  software = list(R = R.version.string, decoupleR = as.character(utils::packageVersion("decoupleR"))),
  runtime_s = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)),
  file.path(OUT, "progeny_parameters.json"), auto_unbox = TRUE, pretty = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "progeny_sessionInfo.txt"))

options(width = 200)
print(sig[, c("comparisonID", "comparison", "n_sig_mlm", "n_sig_mlm_higher", "n_sig_mlm_lower", "n_sig_ulm")])
print(agree[agree$level == "contrast", c("input", "spearman_rho", "sign_agree", "n_sig_mlm", "n_sig_ulm",
                                         "n_sig_both_same_sign", "n_sig_both_opposite_sign")])
print(top[, c("comparisonID", "pathway", "score", "padj")])
message("PROGENY OK")

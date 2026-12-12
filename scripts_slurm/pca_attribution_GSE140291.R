#!/usr/bin/env Rscript
## pca_attribution_GSE140291.R - which design factor drives which principal component
## (skill bulkRNAseq-main-pca-variance-attribution). Reads the PCA scores written by deseq2_analysis_GSE140291.R.
## f_SeqRun (Bern / Crick_2017 / Crick_2018) is nested in f_Facility: its levels determine the facility, so in a
## model holding both, f_Facility is aliased and drop1() has nothing left to attribute to it. Reported honestly with
## (i) the module's independent view over all four f_ factors, (ii) the independent view over the three modelled
## factors, (iii) the dependent view (each factor alone; f_ + comp_ + LRT_ columns), (iv) an independent view inside
## the Crick samples only, where Crick_2017 vs Crick_2018 is crossed with tissue and fraction (1 + 3 per group).
suppressPackageStartupMessages({ library(ggplot2); library(jsonlite) })
PROJECT <- Sys.getenv("RN_PROJECT"); stopifnot(nzchar(PROJECT))
PROJECT_ID <- "GSE140291"
REPO <- file.path(PROJECT, "scripts", "bulkRNAseq-enteric-neuron")
BOOK <- file.path(REPO, "analysis", "01_main_analysis")
WORK <- file.path(PROJECT, "workdir", "01_main_analysis")
FIG  <- file.path(WORK, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
source(file.path(BOOK, "figure_style.R"))
source(file.path(BOOK, "pca_variance_attribution.R"))

rd <- function(f) { d <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character",
                                    na.strings = character(0)); names(d) <- trimws(gsub("\r", "", names(d)))
                    d[] <- lapply(d, function(x) trimws(gsub("\r", "", x))); d }
design <- rd(file.path(REPO, "design", "design.table.txt"))
scores <- read.delim(file.path(WORK, "pca_samples.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
pvar   <- read.delim(file.path(WORK, "pca_variance.tsv"), stringsAsFactors = FALSE)
stopifnot(setequal(scores$sample_id, design$sample.id))
N_PC <- 10; P_CUT <- 0.05

f_all     <- c("f_Facility", "f_Tissue", "f_Fraction", "f_SeqRun")
f_model   <- c("f_Facility", "f_Tissue", "f_Fraction")
f_dep     <- c(grep("^f_", names(design), value = TRUE), grep("^comp_", names(design), value = TRUE),
               grep("^LRT_", names(design), value = TRUE))
stopifnot(all(f_all %in% names(design)))

## r2 of each factor alone per PC (share of that component's variance the factor can account for)
r2_alone <- function(sc, des, factors) {
  idx <- match(sc$sample_id, des$sample.id)
  do.call(rbind, lapply(sprintf("PC%d", seq_len(N_PC)), function(pc) do.call(rbind, lapply(factors, function(f) {
    x <- factor(des[[f]][idx]); if (nlevels(x) < 2) return(NULL)
    data.frame(PC = pc, factor = f, r2_alone = summary(lm(sc[[pc]] ~ x))$r.squared)
  }))))
}
att_ind_all <- pca_variance_attribution(scores, design, f_all,   N_PC, mode = "independent"); att_ind_all$mode <- "independent_all_factors"
att_ind_mod <- pca_variance_attribution(scores, design, f_model, N_PC, mode = "independent"); att_ind_mod$mode <- "independent_modelled_factors"
att_dep     <- pca_variance_attribution(scores, design, f_dep,   N_PC, mode = "dependent")
crick <- scores[design$f_Facility[match(scores$sample_id, design$sample.id)] == "Crick", ]
att_crick   <- pca_variance_attribution(crick, design, c("f_Tissue", "f_Fraction", "f_SeqRun"), N_PC, mode = "independent")
att_crick$mode <- "independent_within_Crick"

att <- rbind(att_ind_all, att_ind_mod, att_dep, att_crick)
r2  <- r2_alone(scores, design, f_dep)
att$r2_alone <- r2$r2_alone[match(paste(att$PC, att$factor), paste(r2$PC, r2$factor))]
r2c <- r2_alone(crick, design, c("f_Tissue", "f_Fraction", "f_SeqRun"))
w <- att$mode == "independent_within_Crick"
att$r2_alone[w] <- r2c$r2_alone[match(paste(att$PC[w], att$factor[w]), paste(r2c$PC, r2c$factor))]
att$percent_variance_PC <- pvar$percent_variance[match(att$PC, pvar$PC)]
att$aliased <- is.na(att$p) & att$mode != "dependent"
att$significant <- !is.na(att$p) & att$p < P_CUT
write.table(att, file.path(WORK, "pca_variance_attribution.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

## factor confounding: cross-tables and Cramer's V of the f_ factors
cv <- function(a, b) { t <- table(a, b); chi <- suppressWarnings(chisq.test(t, correct = FALSE)$statistic)
                       as.numeric(sqrt(chi / (sum(t) * (min(dim(t)) - 1)))) }
conf <- do.call(rbind, combn(f_all, 2, function(p) data.frame(factor_1 = p[1], factor_2 = p[2],
                 cramers_V = cv(design[[p[1]]], design[[p[2]]]),
                 crosstab = paste(apply(as.data.frame(table(design[[p[1]]], design[[p[2]]])), 1,
                                        function(r) sprintf("%s|%s:%s", r[1], r[2], trimws(r[3]))), collapse = "; ")),
                 simplify = FALSE))
write.table(conf, file.path(WORK, "pca_factor_confounding.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

## figures: grey-to-red tiles on -log10 p, dark outline where p < 0.05
plot_att <- function(a, title, subtitle) {
  p <- plot_variance_attribution(a, title, subtitle)
  p + ggplot2::geom_tile(data = a[a$significant, ], ggplot2::aes(component, factor),
                         fill = NA, colour = "#000000", linewidth = 0.6, inherit.aes = FALSE)
}
lab_pc <- sprintf("PC1 %.1f%%, PC2 %.1f%% of variance (32 samples)",
                  pvar$percent_variance[1], pvar$percent_variance[2])
figs <- list(
  independent = plot_att(att_ind_all_plot <- att[att$mode == "independent_all_factors", ],
      "PCA variance attribution - independent", paste0("lm(PC ~ Facility + Tissue + Fraction + SeqRun), drop1 F test\n",
      "blank = aliased (Facility is determined by SeqRun)\n", lab_pc, "; outline: p < 0.05")),
  independent_modelled = plot_att(att[att$mode == "independent_modelled_factors", ],
      "PCA variance attribution - independent, modelled factors", paste0("lm(PC ~ Facility + Tissue + Fraction), drop1 F test\n", lab_pc, "; outline: p < 0.05")),
  dependent = plot_att(att[att$mode == "dependent", ],
      "PCA variance attribution - dependent", paste0("lm(PC ~ factor) per factor, overall F test (confounding tolerated)\n", lab_pc, "; outline: p < 0.05")),
  within_Crick = plot_att(att[att$mode == "independent_within_Crick", ],
      "PCA variance attribution - Crick samples only", "lm(PC ~ Tissue + Fraction + SeqRun) on the 16 Crick samples\n(scores of the all-sample PCA); outline: p < 0.05"))
for (nm in names(figs)) {
  h <- if (nm == "dependent") 7.5 else 3.8
  for (ext in c("png", "pdf"))
    ggsave(file.path(FIG, sprintf("%s.pca_variance_attribution.%s.%s", PROJECT_ID, nm, ext)), figs[[nm]],
           width = 10, height = h, dpi = 200)
}

## console summary for PC1-PC3
for (pc in c("PC1", "PC2", "PC3")) {
  for (md in unique(att$mode)) {
    a <- att[att$PC == pc & att$mode == md, ]
    cat(sprintf("%s [%s] %s\n", pc, md, paste(sprintf("%s p=%s r2=%.2f", a$factor,
        ifelse(is.na(a$p), "NA(aliased)", formatC(a$p, format = "e", digits = 1)), a$r2_alone)[order(a$p)][1:min(6, nrow(a))], collapse = " | ")))
  }
}
jsonlite::write_json(list(date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), n_components = N_PC, p_cut = P_CUT,
    independent_all_factors = f_all, independent_modelled_factors = f_model, dependent_factors = f_dep,
    within_Crick = c("f_Tissue", "f_Fraction", "f_SeqRun"),
    note = "f_SeqRun is nested in f_Facility (Bern run = Bern facility); in the all-factor model f_Facility is aliased (p NA)."),
  file.path(WORK, "pca_variance_attribution_parameters.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DONE\n")

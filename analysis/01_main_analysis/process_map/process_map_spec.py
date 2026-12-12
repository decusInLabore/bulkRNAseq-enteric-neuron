"""Process-map spec - GSE140291 Main_Analysis (skill general-nf-metro-dokumentation-skill).
Single source of truth for the process map shown as the first chapter of the main report book.
Steps = the steps actually run in this project (2026-12-12); spurs = options considered/tested and not carried forward,
each with the decision recorded in the decisions table. Edit here, never the SVG.
"""
SN_COLOUR = "#DC241F"        # main analysis line: London Central-line red (house default)
TITLE = "Project GSE140291 - main bulk RNA-seq analysis: process map"

LINES = [
    ("sn",  "Main analysis (selected path)", SN_COLOUR, None),
    ("alt", "Option considered, not used",   SN_COLOUR, "dotted"),
]

FILES = [
    ("files", "sn_in",  "GEO", "GSE140291: 32 single-end FASTQ"),
    ("file",  "sn_out", "html", "report book + Excel result table"),
]

REGIONS = [
    dict(id="imp", title="Public data and design", line="sn",
         main=[("sn_in", ""), ("ena", "ENA FASTQ (MD5)"), ("design", "Design from GEO"),
               ("model", "Model table")],
         spurs={"sn_in": [("geotab", "GEO tables", "alt")]},
         decisions=[dict(step="Input data", selected="Raw FASTQ from ENA, re-processed here",
                         tested="GEO supplementary count/TMM tables; earlier in-house results",
                         basis="analyst rule: no old results - everything recomputed from FASTQ")]),
    dict(id="nfc", title="Read processing (nf-core/rnaseq 3.28.0)", line="sn",
         main=[("trim", "Trim Galore"), ("star", "STAR GRCm39 r105"), ("rsem", "RSEM counts"),
               ("qc", "MultiQC, strand")],
         spurs={"trim": [("grcm38", "GRCm38 r86", "alt")],
                "star": [("salmon", "Salmon", "alt")]},
         decisions=[dict(step="Reference", selected="Ensembl GRCm39 release-105", tested="GRCm38 release-86 of the publication",
                         basis="current assembly; analyst decision 2026-12-12"),
                    dict(step="Quantification", selected="STAR + RSEM gene-level expected counts",
                         tested="Salmon (pipeline alternative)", basis="house standard (star_rsem); BAMs needed for coverage plots")]),
    dict(id="de", title="Differential expression (DESeq2)", line="sn",
         main=[("filt", "Filter >= 10"), ("wald", "Wald comp_1-11"), ("lrt", "LRT x 3 factors"),
               ("padj", "padj < 0.05")],
         spurs={"filt": [("seqrun", "SeqRun covariate", "alt")],
                "lrt": [("lfc", "log2FC cut-off", "alt")]},
         decisions=[dict(step="Model", selected="~ condition per comparison (model table)", tested="SeqRun covariate",
                         basis="SeqRun nested in Facility (Bern = one run); recorded and shown in PCA attribution, not modelled"),
                    dict(step="Significance", selected="padj < 0.05 (BH), no fold-change threshold", tested="|log2FC| cut-off",
                         basis="analyst decision 2026-12-12")]),
    dict(id="exp", title="Exploratory analysis", line="sn",
         main=[("vst", "VST"), ("top", "Top 1000 genes"), ("pca", "PCA + loadings"),
               ("attr", "PCA attribution")]),
    dict(id="enr", title="Category enrichment", line="sn",
         main=[("gmt", "Project GMT"), ("hyper", "Hypergeometric"), ("fgsea", "fGSEA")]),
    dict(id="rep", title="Reporting", line="sn",
         main=[("xlsx", "Excel table"), ("book", "Report book"), ("sn_out", "")],
         spurs={"book": [("viewer", "bioLOGIC viewer", "alt")]},
         decisions=[dict(step="Interactive viewer", selected="report book first; viewer links as marked placeholders",
                         tested="bioLOGIC viewer GSE140291", basis="viewer is built at the website step after the report")]),
]

LINKS = [
    ("model", "trim", "sn"),
    ("qc", "filt", "sn"),
    ("padj", "vst", "sn"),
    ("attr", "gmt", "sn"),
    ("fgsea", "xlsx", "sn"),
]
LAYOUT = dict(x_spacing=130, y_spacing=50)

#!/bin/bash
#SBATCH --job-name=GSE140291_check
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Post-render checks of the 01_main_analysis book (skills bulkRNAseq-main-analysis-report-book, general-html-report-style,
# bulkRNAseq-main-category-enrichment): (1) check_report.py; (2) GSEA link check - every link of the rendered book is
# parsed with check_links.links(); scatterplot axes must be columns of the analysis gene table (viewer column names)
# and every scatterplot cat_id / category-view id a cat_id of the project category index; the GSEA chapter must carry
# MA, volcano and heatmap links. Before the website exists this stands in for `check_links.py pre`; after the upload run
# check_links.py pre/live (bulkRNAseq-main-build-biologic-website).
set -uo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
REPO=$PROJECT/scripts/bulkRNAseq-enteric-neuron; BOOK=$REPO/analysis/01_main_analysis
HTML=$PROJECT/html_local/01_main_analysis; W=$PROJECT/workdir/01_main_analysis
PYLIB=$PROJECT/envs/check_report_pylib
module purge; ml Singularity/3.6.4
SX="singularity exec --cleanenv -B /nemo -B /camp -B /flask --env PYTHONPATH=$PYLIB:$REPO/claude_skills/bulkRNAseq-main-build-biologic-website/scripts $IMAGE"
if [ ! -d "$PYLIB/yaml" ]; then $SX python3 -m pip install --no-cache-dir --target "$PYLIB" "pyyaml==6.0.2"; fi
$SX python3 "$REPO/claude_skills/general-html-report-style/style/check_report.py" "$HTML" --quarto "$BOOK/_quarto.yml" --json "$W/check_report.json"; rc1=$?
echo "CHECK_REPORT EXIT: $rc1"
$SX python3 - "$HTML" "$W" <<'PY'
import sys, csv, json, collections, re, urllib.parse as up
from check_links import links
html, w = sys.argv[1], sys.argv[2]
csv.field_size_limit(10**9)
main_cols = set(next(csv.reader(open(f"{w}/GSE140291.gene.table.tsv"), delimiter="\t")))
cats = {r["cat_id"] for r in csv.DictReader(open(f"{w}/categories/GSE140291.category_index.tsv"), delimiter="\t")}
L = links(html, "https://biologic.crick.ac.uk"); miss = collections.defaultdict(set); n = collections.Counter()
for u in L:
    pu = up.urlparse(u); parts = pu.path.strip("/").split("/"); qs = up.parse_qs(pu.query)
    kind = parts[1] if len(parts) > 1 else ""; n[kind] += 1
    if kind == "scatterplot":
        for ax in qs.get("x_axis", []) + qs.get("y_axis", []):
            if ax not in main_cols: miss["scatter_axis"].add(ax)
        for c in qs.get("cat_id", []):
            n["scatterplot_cat_id"] += 1
            if c not in cats: miss["scatter_cat_id"].add(c)
    elif kind == "category-view" and len(parts) > 2 and up.unquote(parts[2]) not in cats: miss["cat_id"].add(parts[2])
g = open(f"{html}/11_gsea.htm", errors="replace").read().replace("&amp;", "&").replace("\\u0026", "&").replace("\\/", "/")
per = {}
for m in re.finditer(r"scatterplot\?x_axis=contrast_(\d+)_lg2BaseMean_[^\"'&]+&y_axis=contrast_\d+_logFC_[^\"'&]+&cat_id=", g):
    per[m.group(1)] = per.get(m.group(1), 0) + 1
res = {"links_by_kind": dict(n), "unique_links": len(L), "gsea_html_MA_links_per_contrast": per,
       "missing": {k: sorted(v)[:50] for k, v in miss.items()}, "ok": not miss and len(per) == 11}
json.dump(res, open(f"{w}/check_gsea_links.json", "w"), indent=1); print(json.dumps(res, indent=1))
sys.exit(0 if res["ok"] else 1)
PY
rc2=$?
echo "GSEA LINK CHECK EXIT: $rc2"
[ $rc1 -eq 0 ] && [ $rc2 -eq 0 ] && echo "ALL CHECKS PASSED" || { echo "CHECKS FAILED"; exit 1; }

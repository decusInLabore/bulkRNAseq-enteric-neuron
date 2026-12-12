#!/usr/bin/env python3
"""
GSE140291 claims review (stand-alone evaluation; NOT part of the report book, html_local,
the bioLOGIC website or the delivery folder).

Compares claims of Obata et al. 2020 (Nature 578:284, doi:10.1038/s41586-020-1975-8) that concern
the enteric-neuron nuclear RNA-seq with the results of THIS re-analysis.

Inputs (read-only):
  * paper PDF (full text incl. figure legends, Methods, Extended Data legends) via pypdf
  * workdir/01_main_analysis tables of this project (dge/, dge_summary.tsv, pca_*.tsv,
    normalised_counts.tsv, vst.tsv, deseq2_parameters.json)
  * nf-core pipeline_info (software versions / params) and design/GSE140291.analysis.settings.json
    - used only for the methods_differences sheet
No earlier project's outputs, no GEO supplementary tables, no paper supplementary tables are read.

Every evidence number is computed here from those tables; every quote is checked to occur verbatim
(whitespace/hyphenation-insensitive) in the PDF text, and the PDF page is located automatically.
Thresholds: padj < 0.05 is the project threshold. Where the paper's own CUEG criterion
(log2FC > 1.5 and P < 0.05) is applied, it is applied ONLY to mirror the paper's stated criterion
for that claim (C05) and is labelled as such.

Output: workdir/claims_review/GSE140291.paper_claims_review.xlsx
Run:    python3 build_claims_review.py      (pandas, numpy, scipy, openpyxl, pypdf; light, < 1 min)
"""
import hashlib
import json
import os
import re
import unicodedata
from datetime import datetime

import numpy as np
import pandas as pd
from pypdf import PdfReader
from scipy import stats

PROJ = ("/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/"
        "693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis")
W = f"{PROJ}/workdir/01_main_analysis"
REPO = f"{PROJ}/scripts/bulkRNAseq-enteric-neuron"
NFC = f"{PROJ}/workdir/nfcore_rnaseq/rnaseq-results/pipeline_info"
PDF = ("/nemo/stp/babs/working/boeings/claude/claude-science-data/orgs/cd9b5985-fd21-4bab-854b-e32b10401e3b/"
       "artifacts/proj_3f75e55bbf4c/4e611cf7-7222-472d-8aae-7c1140b1b6d4/v539b97ea_s41586-020-1975-8.pdf")
OUTDIR = os.environ.get("CLAIMS_OUTDIR", f"{PROJ}/workdir/claims_review")
OUT = f"{OUTDIR}/GSE140291.paper_claims_review.xlsx"
PADJ = 0.05

# ----------------------------------------------------------------------------------------------
# paper text
# ----------------------------------------------------------------------------------------------
reader = PdfReader(PDF)
pages = [(p.extract_text() or "") for p in reader.pages]


def norm(s):
    s = unicodedata.normalize("NFKC", s).lower()
    return re.sub(r"[\s\-\u2010\u2011\u2012\u2013\u2014\u2212]", "", s)


npages = [norm(p) for p in pages]
JOURNAL = {i + 1: 284 + i for i in range(6)}  # PDF p.1-6 = journal pp. 284-289


def locate(quote):
    q = norm(quote)
    hits = [i + 1 for i, p in enumerate(npages) if q in p]
    if not hits:  # quote crossing a page break
        joined = "".join(npages)
        if q in joined:
            pos = joined.index(q)
            cum = np.cumsum([len(p) for p in npages])
            hits = [int(np.searchsorted(cum, pos, side="right")) + 1]
    if not hits:
        raise ValueError(f"quote not found verbatim in PDF text: {quote!r}")
    pg = hits[0]
    return f"PDF p.{pg}" + (f" (journal p.{JOURNAL[pg]})" if pg in JOURNAL else " (Methods / Extended Data, online)")


# ----------------------------------------------------------------------------------------------
# re-analysis tables
# ----------------------------------------------------------------------------------------------
summ = pd.read_csv(f"{W}/dge_summary.tsv", sep="\t").set_index("comparisonID")
for _c in ["n_numerator", "n_reference", "genes_in_fit", "genes_tested", "significant", "up", "down"]:
    summ[_c] = pd.to_numeric(summ[_c], errors="coerce").astype("Int64")
dge = {c: pd.read_csv(f"{W}/dge/GSE140291.{c}.dge.tsv", sep="\t") for c in [f"comp_{i}" for i in range(1, 12)]}
for k in ["LRT_Facility", "LRT_Tissue", "LRT_Fraction"]:
    dge[k] = pd.read_csv(f"{W}/dge/GSE140291.{k}.dge.tsv", sep="\t")
nc = pd.read_csv(f"{W}/normalised_counts.tsv", sep="\t")
vst = pd.read_csv(f"{W}/vst.tsv", sep="\t")
ps = pd.read_csv(f"{W}/pca_samples.tsv", sep="\t").set_index("sample_id")
pvar = pd.read_csv(f"{W}/pca_variance.tsv", sep="\t").set_index("PC")["percent_variance"]
attr = pd.read_csv(f"{W}/pca_variance_attribution.tsv", sep="\t")
dpar = json.load(open(f"{W}/deseq2_parameters.json"))
samples = [c for c in nc.columns if c not in ("gene_id", "gene_name")]


def grp(s):
    return s.rsplit("_", 1)[0]


def gl(comp, gene):
    d = dge[comp]
    r = d[d.gene_name == gene]
    if r.empty:
        return None
    assert len(r) == 1, (comp, gene)
    return r.iloc[0]


def e(x):
    return "NA" if pd.isna(x) else f"{x:.2g}"


def gstr(comp, gene):
    r = gl(comp, gene)
    if r is None:
        return f"{gene}: not in table (count filter)"
    return f"{gene} log2FC={r.log2FC:.2f}, padj={e(r.padj)}"


def dfile(comp):
    return f"dge/GSE140291.{comp}.dge.tsv [gene_name, log2FC, padj]"


def nsig(comp):
    s = summ.loc[comp]
    return (f"{comp} ({s.comparison}; n={s.n_numerator} vs {s.n_reference}): {s.significant} genes padj<{PADJ} "
            f"({s.up} up, {s.down} down) of {s.genes_tested} tested [dge_summary.tsv: significant, up, down, genes_tested]")


# comp_3 = ColPos vs SiPos (8 vs 8, both facilities) mirrors the paper's SPF CUEG analysis
c3 = dge["comp_3"]
up3 = c3[(c3.padj < PADJ) & (c3.log2FC > 0)].sort_values("padj").reset_index(drop=True)
up3["rank"] = np.arange(1, len(up3) + 1)
n_paper_crit = int(((c3.padj < PADJ) & (c3.log2FC > 1.5)).sum())
n_paper_crit_raw = int(((c3.pvalue < PADJ) & (c3.log2FC > 1.5)).sum())
n_paper_crit_mle = int(((c3.padj < PADJ) & (c3.log2FC_MLE > 1.5)).sum())
n3 = int(summ.loc["comp_3", "significant"])


def rank3(g):
    r = up3.loc[up3.gene_name == g, "rank"]
    return int(r.iloc[0]) if len(r) else None


# per-facility colon/SI ratios of group means (normalised counts, neuronal nuclei)
ncid = nc.set_index("gene_id")[samples]
gmean = ncid.T.groupby(ncid.columns.map(grp)).mean().T
lrC = np.log2((gmean["Crick_ColPos"] + 1) / (gmean["Crick_SiPos"] + 1))
lrB = np.log2((gmean["Bern_ColPos"] + 1) / (gmean["Bern_SiPos"] + 1))
name2id = dict(zip(nc.gene_name, nc.gene_id))


def fac_ratio(g):
    gid = name2id[g]
    v = ncid.loc[gid]
    sepC = bool(v[[s for s in samples if grp(s) == "Crick_ColPos"]].min() > v[[s for s in samples if grp(s) == "Crick_SiPos"]].max())
    sepB = bool(v[[s for s in samples if grp(s) == "Bern_ColPos"]].min() > v[[s for s in samples if grp(s) == "Bern_SiPos"]].max())
    return (f"{g}: Crick ColPos/SiPos mean {gmean.at[gid,'Crick_ColPos']:.1f}/{gmean.at[gid,'Crick_SiPos']:.1f} "
            f"(log2 ratio {lrC[gid]:.2f}, samples separate={sepC}); Bern {gmean.at[gid,'Bern_ColPos']:.1f}/"
            f"{gmean.at[gid,'Bern_SiPos']:.1f} (log2 ratio {lrB[gid]:.2f}, samples separate={sepB})"), lrC[gid], lrB[gid], sepC, sepB


up_ids = up3.gene_id.tolist()
both_up = int(((lrC[up_ids] > 0) & (lrB[up_ids] > 0)).sum())

# neuronal-only PCA, same recipe as the main analysis (vst blind, top 1000 variable genes, centred, not scaled)
pos = [s for s in samples if grp(s).endswith("Pos")]
X = vst[pos].values
top = np.argsort(X.var(axis=1))[::-1][:1000]
Xc = X[top] - X[top].mean(axis=1, keepdims=True)
U, S, Vt = np.linalg.svd(Xc.T, full_matrices=False)
pv_pos = S ** 2 / np.sum(S ** 2) * 100
sc = pd.DataFrame(U[:, :4] * S[:4], index=pos, columns=["PC1", "PC2", "PC3", "PC4"])
sc["tissue"] = ["Colon" if "Col" in s else "SI" for s in pos]
sc["fac"] = [s.split("_")[0] for s in pos]


def separated(d, pc, col):
    g = d.groupby(col)[pc]
    return bool(g.min().max() > g.max().min())


POS = {}
for i, pc in enumerate(["PC1", "PC2", "PC3", "PC4"]):
    POS[pc] = dict(var=pv_pos[i],
                   r2t=stats.pearsonr(sc[pc], sc.tissue == "Colon")[0] ** 2,
                   r2f=stats.pearsonr(sc[pc], sc.fac == "Crick")[0] ** 2,
                   sept=separated(sc, pc, "tissue"), sepf=separated(sc, pc, "fac"))
pos_pca_str = "; ".join(
    f"{pc} {v['var']:.1f}% (R2 tissue {v['r2t']:.2f}, R2 facility {v['r2f']:.2f}, tissue separates={v['sept']}, "
    f"facility separates={v['sepf']})" for pc, v in POS.items())
assert POS["PC1"]["sept"] and not POS["PC2"]["sepf"]

# sex from sex-linked expression (normalised counts)
ncg = nc.set_index("gene_name")[samples]
xist = ncg.loc["Xist"]
ychr = ncg.loc[["Ddx3y", "Eif2s3y", "Uty", "Kdm5d"]]
sex = pd.Series(np.where(xist > 1000, "F", "M"), index=samples)
crick_f = [s for s in samples if s.startswith("Crick") and sex[s] == "F"]
crick_m = [s for s in samples if s.startswith("Crick") and sex[s] == "M"]
bern_f = [s for s in samples if s.startswith("Bern") and sex[s] == "F"]
bern_m = [s for s in samples if s.startswith("Bern") and sex[s] == "M"]
bern_reps = {"M": sorted({s.rsplit('_', 1)[1] for s in bern_m}), "F": sorted({s.rsplit('_', 1)[1] for s in bern_f})}


def sex_str(ss):
    return (f"Xist {xist[ss].min():.0f}-{xist[ss].max():.0f}, Ddx3y {ychr.loc['Ddx3y', ss].min():.1f}-"
            f"{ychr.loc['Ddx3y', ss].max():.1f}")


crick_f_runs = sorted(set(ps.loc[crick_f, "f_SeqRun"]))
crick_m_runs = sorted(set(ps.loc[crick_m, "f_SeqRun"]))
bs = sc[sc.fac == "Bern"].copy()
bs["F"] = [sex[s] == "F" for s in bs.index]
sexpc = {}
for pc in ["PC1", "PC2", "PC3", "PC4"]:
    r = bs[pc] - bs.groupby("tissue")[pc].transform("mean")
    rr, pp = stats.pearsonr(r, bs.F)
    sexpc[pc] = (rr ** 2, pp)
sexpc_str = "; ".join(f"{pc} R2={v[0]:.2f} (p={v[1]:.2f})" for pc, v in sexpc.items())
assert all(v[1] > 0.1 for v in sexpc.values())

# all-sample PCA, Crick subset
cr = ps[ps.f_Facility == "Crick"]


def rng(d, pc, col):
    g = d.groupby(col)[pc].agg(["min", "max"])
    return "; ".join(f"{k} {r['min']:.1f}..{r['max']:.1f}" for k, r in g.iterrows())


def attr_r2(pc, factor):
    r = attr[(attr["mode"] == "independent_all_factors") & (attr.PC == pc) & (attr.factor == factor)].iloc[0]
    return f"{factor} R2={r.r2_alone:.3f}, p={e(r.p)}"


MK = {"neuronal": ["Ret", "Chat", "Camk2a", "Elavl3", "Elavl4", "Nos1", "Tubb3"],
      "glial": ["Sox10", "Gfap", "Cdh19", "Entpd2", "S100b", "Plp1"],
      "macrophage": ["Itgam", "Cd163", "H2-Ab1", "Mrc1", "Retnla"]}


def mk_eval(comp, cls):
    want_up = cls == "neuronal"
    ok = same_dir = 0
    for g in MK[cls]:
        r = gl(comp, g)
        if r is None:
            continue
        if (r.log2FC > 0) == want_up:
            same_dir += 1
            if not pd.isna(r.padj) and r.padj < PADJ:
                ok += 1
    txt = (f"{comp}: {ok}/{len(MK[cls])} padj<{PADJ} in expected direction, {same_dir}/{len(MK[cls])} same sign [" +
           "; ".join(gstr(comp, g) for g in MK[cls]) + "]")
    return ok, len(MK[cls]), txt, same_dir


# ----------------------------------------------------------------------------------------------
# processing-difference notes
# ----------------------------------------------------------------------------------------------
PD_DE = ("Paper: Trim Galore 0.4.2, STAR 2.5.2 + RSEM 1.3.0 on GRCm38 Ensembl release-86, DESeq2 1.14.1 (Methods). "
         "Here: nf-core/rnaseq 3.28.0 (STAR + RSEM, versions in methods_differences) on GRCm39 Ensembl release-105, "
         f"DESeq2 {dpar['DESeq2_version']}, betaPrior=TRUE (same as paper), per-comparison normalisation. Gene models, "
         "filtering and DESeq2 version differ, so exact gene numbers are not expected to match.")
PD_CUEG = PD_DE + (" CUEG criterion: paper log2FC>1.5 and P<0.05 (legend says P, axis shows adjusted P); "
                   "project threshold padj<0.05 only.")
PD_PCA = ("PCA here: vst(blind=TRUE), top 1000 variable genes, centred, not scaled (deseq2_parameters.json: pca); "
          "the paper does not state its PCA gene set. GRCm39 r105 vs GRCm38 r86.")
PD_SEX = "Read-out is sex-linked gene expression (Xist, Y genes); insensitive to the pipeline differences."
PD_NA = "Not applicable (claim rests on data/methods outside GSE140291)."

# ----------------------------------------------------------------------------------------------
# claims
# ----------------------------------------------------------------------------------------------
claims = []


def add(**k):
    k["page_source"] = locate(k["quote"]) + (f"; {k.pop('fig')}" if k.get("fig") else "")
    claims.append(k)


add(quote="the intrinsic neural networks of the colon exhibit unique transcriptional profiles that are controlled "
          "by the combined effects of host genetic programs and microbial colonization",
    fig="Abstract", dataset="GSE140291 (segment) + GSE140290 GF vs SPF (microbiota)", scope="partly in scope",
    testable="partly",
    evidence=nsig("comp_3") + f". Neuronal-only PCA (derived here from vst.tsv): {pos_pca_str}.",
    verdict="supported",
    rationale=f"Testable part (colon neurons have a distinct profile vs SI neurons in SPF mice) is reproduced: {n3} "
              "genes differ and PC1 of the neuronal PCA separates colon from SI completely. The microbial "
              "colonization part needs germ-free samples (GSE140290) and is not tested here.",
    proc=PD_DE)

rA = gl("comp_3", "Ahr")
frA = fac_ratio("Ahr")
assert rA.padj < PADJ and rA.log2FC > 0 and frA[3] and frA[4]
add(quote="Microbiota-induced expression of AHR in neurons of the distal gastrointestinal tract",
    fig="Abstract", dataset="GSE140290 GF vs SPF + GSE140291 (colon vs SI) + immunostaining", scope="partly in scope",
    testable="partly",
    evidence=f"{dfile('comp_3')}: Ahr log2FC={rA.log2FC:.2f}, padj={e(rA.padj)}, rank {rank3('Ahr')} of {len(up3)} "
             f"colon-up genes by padj. normalised_counts.tsv (group means): {frA[0]}.",
    verdict="supported",
    rationale="Distal (colon > SI) neuronal Ahr expression is reproduced in both facilities. 'Microbiota-induced' "
              "needs GF/antibiotic samples and is not tested here.",
    proc=PD_DE)

add(quote="To minimize potential variation in gene expression due to diet or other environmental factors, we used "
          "mice from two independent animal facilities",
    fig="Results, Fig. 1b", dataset="GSE140291 Crick vs Bern", scope="in scope", testable="partly",
    evidence=(f"{nsig('comp_4')}. {nsig('comp_5')}. LRT_Facility: {summ.loc['LRT_Facility','significant']} genes "
              f"padj<{PADJ} (all 32 samples) [dge_summary.tsv]. Neuronal-only PCA PC2 {POS['PC2']['var']:.1f}% "
              f"R2 facility {POS['PC2']['r2f']:.2f}. Of the {len(up3)} comp_3 colon-up genes, {both_up} have colon>SI "
              f"group means in BOTH facilities [normalised_counts.tsv]."),
    verdict="partially supported",
    rationale="Pooling two facilities gave colon-vs-SI calls that are direction-consistent in both facilities "
              f"({both_up}/{len(up3)}). But facility itself is a large source of variation (comp_4: "
              f"{summ.loc['comp_4','significant']} genes differ between Bern and Crick colon neurons, close to the "
              f"{n3} of comp_3), and some highlighted CUEGs are facility-specific "
              "(Dand5, Prr5). Facility is fully confounded with sequencing run (f_SeqRun nested in facility).",
    proc=PD_DE + " Facility is not a model term in comp_3 here (~ condition over 8 vs 8); the paper does not state "
                 "whether facility was modelled.")

add(quote="Transcriptional profiles of neuronal nuclei clustered exclusively according to the intestinal segment of origin",
    fig="Results; Extended Data Fig. 1m", dataset="GSE140291", scope="in scope", testable="yes",
    evidence=(f"Neuronal-only PCA (16 eGFP+ samples, derived here from vst.tsv, same recipe as main PCA): {pos_pca_str}. "
              f"All-sample PCA (pca_variance.tsv / pca_variance_attribution.tsv): PC2 {pvar['PC2']:.1f}% "
              f"{attr_r2('PC2','f_Tissue')}."),
    verdict="partially supported",
    rationale="Segment is the dominant structure: neuronal PC1 separates colon from SI completely "
              f"(R2 tissue {POS['PC1']['r2t']:.2f}). 'Exclusively' is too strong: the second axis "
              f"(PC2, {POS['PC2']['var']:.1f}%) is driven by facility (R2 {POS['PC2']['r2f']:.2f}).",
    proc=PD_PCA)

add(quote="identified 254 genes that were upregulated in enteric neurons of the colon",
    fig="Results; Fig. 1b; Supplementary Table 1", dataset="GSE140291 Crick + Bern (SPF)", scope="in scope",
    testable="yes",
    evidence=(nsig("comp_3") + f". Paper criterion mirrored for comparison only (shrunken log2FC>1.5 and padj<{PADJ}): "
              f"{n_paper_crit} genes; with raw pvalue<{PADJ}: {n_paper_crit_raw}; with MLE log2FC>1.5 and padj<{PADJ}: "
              f"{n_paper_crit_mle} [dge/GSE140291.comp_3.dge.tsv: log2FC, log2FC_MLE, pvalue, padj]."),
    verdict="partially supported",
    rationale=f"A colon-up gene set exists and is of similar size under the paper's criterion ({n_paper_crit} vs 254, "
              f"{(n_paper_crit-254)/254*100:+.0f}%), but the exact number is not reproduced. At the project threshold "
              f"(padj<{PADJ}, no fold-change cut-off) there are {summ.loc['comp_3','up']} colon-up genes. Gene identity "
              "could not be compared: Supplementary Table 1 is not in the PDF and was not used.",
    proc=PD_CUEG)

top6 = ["Pou3f3", "Ano5", "Pde1c", "Unc5d", "Col25a1", "Pantr2"]
assert all(rank3(g) is not None for g in top6)
add(quote="Among the top differentially expressed SPF CUEGs were genes that are implicated in neuronal development and function",
    fig="Results (Pou3f3, Ano5, Pde1c, Unc5d, Col25a1, Pantr2); Fig. 1b", dataset="GSE140291", scope="in scope",
    testable="yes",
    evidence=f"{dfile('comp_3')}: " + "; ".join(f"{gstr('comp_3', g)}, rank {rank3(g)}/{len(up3)}" for g in top6),
    verdict="supported",
    rationale=f"All six named genes are colon-up at padj<0.05 and rank in the top {max(rank3(g) for g in top6)} "
              f"colon-up genes by padj (Pou3f3 rank {rank3('Pou3f3')}).",
    proc=PD_DE)

add(quote="the ostensibly homogeneous intrinsic neural networks along the mammalian intestine express segment-specific "
          "transcriptional programs",
    fig="Results (nRNA-seq + RNAscope, Extended Data Fig. 2a)", dataset="GSE140291 + RNAscope", scope="in scope",
    testable="partly",
    evidence=nsig("comp_3") + (f". LRT_Tissue (all 32 samples, Colon/SI): {summ.loc['LRT_Tissue','significant']} genes "
                               f"padj<{PADJ} [dge_summary.tsv]."),
    verdict="supported",
    rationale=f"The nRNA-seq part is reproduced ({n3} genes differ between colon and SI neurons; colon/SI separation on "
              "neuronal PC1). The RNAscope validation is outside these data.",
    proc=PD_DE)

fr6 = [fac_ratio(g) for g in ["Pou3f3", "Pde1c", "Pantr2", "Ano5", "Unc5d", "Col25a1"]]
assert all(x[3] and x[4] for x in fr6)
add(quote="Pou3f3, Pde1c, Pantr2, Ano5, Unc5d and Col25a1 are expressed at higher levels in colonic versus small "
          "intestine neurons in both SPF (a) and germ-free (b) mice",
    fig="Extended Data Fig. 2a,b legend", dataset="GSE140291 (SPF, a) + GSE140290 (GF, b)", scope="partly in scope",
    testable="partly",
    evidence="normalised_counts.tsv group means: " + " | ".join(x[0] for x in fr6) + f". comp_3: all padj<{PADJ}.",
    verdict="supported",
    rationale="SPF part: all six genes are higher in colon neurons in both facilities, and colon and SI samples do not "
              "overlap for any of them. The germ-free part is not tested here.",
    proc=PD_DE + " Paper shows TPM; here DESeq2 normalised counts.")

frD, frP = fac_ratio("Dand5"), fac_ratio("Prr5")
for g in ["Ahr", "Dand5", "Prr5"]:
    assert gl("comp_3", g).padj < PADJ and gl("comp_3", g).log2FC > 1.5
add(quote="three fully annotated genes—Ahr, Dand5 and Prr5—were also present in the list of SPF CUEGs",
    fig="Results; Supplementary Table 1", dataset="GSE140291 (list membership) + GSE140290", scope="in scope",
    testable="yes",
    evidence=(f"{dfile('comp_3')}: " + "; ".join(f"{gstr('comp_3', g)}, rank {rank3(g)}/{len(up3)}" for g in
                                                   ["Ahr", "Dand5", "Prr5"])
              + f". normalised_counts.tsv: {frD[0]} | {frP[0]}. {dfile('comp_4')} (Bern vs Crick ColPos): "
              + f"{gstr('comp_4','Dand5')}; {gstr('comp_4','Prr5')}."),
    verdict="supported",
    rationale=f"All three are colon-up at padj<0.05 and pass the paper's own criterion (log2FC>1.5). Caveat: Dand5 and "
              f"Prr5 are colon-enriched only in Bern neurons (Crick log2 colon/SI ratio {frD[1]:.2f} and {frP[1]:.2f}), "
              "and Prr5 is higher in Bern than in Crick colon neurons. The microbiota-dependent list that these genes "
              "were intersected with also comes from Bern mice only.",
    proc=PD_CUEG)

rF = gl("comp_3", "Fam20c")
assert not rF.padj < PADJ
add(quote="Several of the microbiota-dependent CUEGs (such as Fam20c) were absent from the list of SPF CUEGs",
    fig="Results", dataset="GSE140291 (absence) + GSE140290", scope="partly in scope", testable="partly",
    evidence=f"{dfile('comp_3')}: Fam20c log2FC={rF.log2FC:.2f}, pvalue={e(rF.pvalue)}, padj={e(rF.padj)} (not in the "
             f"padj<{PADJ} colon-up list).",
    verdict="supported",
    rationale="Fam20c does not reach padj<0.05 for colon vs SI in SPF neurons, consistent with absence from SPF CUEGs. "
              f"The nominal p<0.05 at log2FC {rF.log2FC:.2f} means the paper's 'comparable levels throughout the ENS' "
              "is only approximately true. Microbiota regulation is not tested here.",
    proc=PD_DE)

add(quote="In the muscularis externa of the colon of SPF mice, AHR was expressed predominantly in myenteric neurons",
    fig="Results; Fig. 2a; Extended Data Fig. 4a (TPM)", dataset="immunostaining + GSE140291 (TPM, ED Fig. 4a)",
    scope="partly in scope", testable="partly",
    evidence=f"{dfile('comp_1')}: {gstr('comp_1','Ahr')}; {dfile('comp_8')} (Crick): {gstr('comp_8','Ahr')}; "
             f"{dfile('comp_9')} (Bern): {gstr('comp_9','Ahr')}.",
    verdict="supported",
    rationale="At the nuclear-RNA level, Ahr is higher in eGFP+ (neuronal) than in eGFP- colon nuclei, both overall "
              "and in each facility. The protein/immunostaining evidence is outside these data.",
    proc=PD_DE)
for c in ["comp_1", "comp_8", "comp_9"]:
    assert gl(c, "Ahr").padj < PADJ and gl(c, "Ahr").log2FC > 0

add(quote="The lower expression of Ahr in myenteric neurons of the small intestine in comparison to the colon was also confirmed",
    fig="Results; Extended Data Fig. 4a, j-l", dataset="RNAscope + GSE140291 (TPM, ED Fig. 4a)", scope="partly in scope",
    testable="yes",
    evidence=f"{dfile('comp_3')}: {gstr('comp_3','Ahr')}. normalised_counts.tsv: {frA[0]}. "
             f"{dfile('comp_2')} (SiPos vs SiNeg): {gstr('comp_2','Ahr')}.",
    verdict="supported",
    rationale=f"Ahr is lower in SI than in colon neurons (comp_3 log2FC {rA.log2FC:.2f}, padj {e(rA.padj)}), with no "
              "sample overlap in either facility. In SI, neuronal Ahr is not enriched over non-neuronal nuclei.",
    proc=PD_DE)

add(quote="The systematic comparison of neuronal transcriptomes that represent distinct intestinal segments and "
          "microbiota states of mice enabled us to identify the transcription factor AHR",
    fig="Discussion", dataset="GSE140291 + GSE140290", scope="partly in scope", testable="partly",
    evidence=f"{dfile('comp_3')}: Ahr log2FC={rA.log2FC:.2f}, padj={e(rA.padj)}, rank {rank3('Ahr')}/{len(up3)} colon-up.",
    verdict="supported",
    rationale="The segment half of the argument holds: Ahr is a strong colon-up neuronal gene. The microbiota half "
              "needs GSE140290.",
    proc=PD_DE)

for cls, q in [("neuronal", "Coloured dots indicate genes specific to enteric neurons (Ret, Chat, Camk2a, Elavl3, Elavl4, Nos1 and Tubb3)"),
               ("glial", "glial cells (Sox10, Gfap, Cdh19, Entpd2, S100b and Plp1)"),
               ("macrophage", "muscular macrophages (Itgam, Cd163, H2-Ab1, Mrc1 and Retnla)")]:
    a8, a10, a9, a11 = (mk_eval(c, cls) for c in ["comp_8", "comp_10", "comp_9", "comp_11"])
    direction = "higher" if cls == "neuronal" else "lower"
    frac = (a8[0] + a10[0]) / (a8[1] + a10[1])
    verdict = "supported" if frac >= 0.75 else "partially supported"
    add(quote=q, fig="Extended Data Fig. 1l legend (eGFP+ vs eGFP- volcano, colon and SI, n = 4 mice Crick)",
        dataset="GSE140291 Crick (eGFP+ vs eGFP-)", scope="in scope", testable="yes",
        evidence=f"[{dfile('comp_8')}] {a8[2]} || [{dfile('comp_10')}] {a10[2]} || Bern for reference: {a9[2]} || {a11[2]}",
        verdict=verdict,
        rationale=(f"Expected: {cls} markers {direction} in eGFP+ nuclei. Crick colon {a8[0]}/{a8[1]} and Crick SI "
                   f"{a10[0]}/{a10[1]} reach padj<0.05 in the expected direction ({a8[3]}/{a8[1]} and {a10[3]}/{a10[1]} "
                   f"have the same sign). Bern colon {a9[0]}/{a9[1]}, Bern SI {a11[0]}/{a11[1]} (verdict uses Crick, "
                   "matching the paper's n = 4 Crick)."),
        proc=PD_DE)

for fr_ in ["Neuronal", "NonNeuronal"]:
    assert separated(cr[cr.f_Fraction == fr_], "PC2", "f_Tissue")
assert separated(cr, "PC1", "f_Fraction")
add(quote="Segregation of nuclear transcriptomes according to their neuronal versus non-neuronal origin and anatomical "
          "location along the gut",
    fig="Extended Data Fig. 1m legend (n = 4 mice, Crick)", dataset="GSE140291 Crick", scope="in scope", testable="yes",
    evidence=(f"pca_samples.tsv (all 32 samples; Crick subset): PC1 ({pvar['PC1']:.1f}%) by fraction: "
              f"{rng(cr,'PC1','f_Fraction')}; PC2 ({pvar['PC2']:.1f}%) by tissue in Neuronal: "
              f"{rng(cr[cr.f_Fraction=='Neuronal'],'PC2','f_Tissue')}; in NonNeuronal: "
              f"{rng(cr[cr.f_Fraction=='NonNeuronal'],'PC2','f_Tissue')}. pca_variance_attribution.tsv: PC1 "
              f"{attr_r2('PC1','f_Fraction')}; PC2 {attr_r2('PC2','f_Tissue')}."),
    verdict="supported",
    rationale="Crick samples separate completely by fraction on PC1 and by segment on PC2 within each fraction.",
    proc=PD_PCA + " The paper's ED Fig. 1m PCA has Crick samples only; here the PCA was fitted on all 32 samples and "
                  "the Crick samples were read out.")

add(quote="we used eight nuclear isolates (four from Crick, and four from Bern, mice), each representing three mice",
    fig="Methods (RNA sequencing)", dataset="GSE140291", scope="in scope", testable="partly",
    evidence=(f"dge_summary.tsv comp_3: n_numerator={summ.loc['comp_3','n_numerator']}, "
              f"n_reference={summ.loc['comp_3','n_reference']}; comp_4/comp_5 n = "
              f"{summ.loc['comp_4','n_numerator']} vs {summ.loc['comp_4','n_reference']} per facility."),
    verdict="supported",
    rationale="GEO holds 8 neuronal isolates per segment (4 Crick + 4 Bern). That each isolate pools three mice "
              "cannot be checked from expression data.",
    proc="None relevant (sample counts).")

assert len(crick_f) == 4
add(quote="All mice in the Crick samples were male.",
    fig="Methods (RNA sequencing)", dataset="GSE140291 Crick", scope="in scope", testable="yes",
    evidence=(f"normalised_counts.tsv [gene_name Xist, Ddx3y, Eif2s3y, Uty, Kdm5d]: female-type profile in "
              f"{len(crick_f)}/16 Crick samples ({', '.join(crick_f)}; {sex_str(crick_f)}); male-type in "
              f"{len(crick_m)} ({sex_str(crick_m)}). Female-type Crick samples are all f_SeqRun {crick_f_runs} "
              f"[pca_samples.tsv: f_SeqRun]; male-type are {crick_m_runs}."),
    verdict="not supported",
    rationale="Replicate 4 of every Crick group (the Crick_2017 sequencing run) has high Xist and no Y-chromosome gene "
              "expression, which indicates female (or female-dominated) pools. Possible explanations: the Crick_2017 "
              "isolates came from female mice, or the Methods statement refers to the 2018 isolates only. To be "
              "checked with the lab.",
    proc=PD_SEX)

assert len(bern_f) == 8 and len(bern_m) == 8
add(quote="Two of the Bern samples were generated from male and two from female mice.",
    fig="Methods (RNA sequencing)", dataset="GSE140291 Bern", scope="in scope", testable="yes",
    evidence=(f"normalised_counts.tsv: Bern replicates {bern_reps['M']} male-type ({sex_str(bern_m)}), replicates "
              f"{bern_reps['F']} female-type ({sex_str(bern_f)}), consistently in all four Bern groups."),
    verdict="supported",
    rationale="Two male-type and two female-type isolates in each Bern group, with the same replicate numbers in all "
              "four groups.",
    proc=PD_SEX)

add(quote="Male and female samples were indistinguishable by principal component analysis.",
    fig="Methods (RNA sequencing)", dataset="GSE140291", scope="in scope", testable="partly",
    evidence=(f"Neuronal-only PCA (derived here from vst.tsv), Bern neuronal samples (4 M, 4 F), tissue-centred PC "
              f"scores vs sex: {sexpc_str}. Crick female-type samples coincide with f_SeqRun {crick_f_runs}, "
              f"so sex and run cannot be separated for Crick."),
    verdict="supported",
    rationale="No PC1-PC4 association with sex in Bern neuronal samples (all p>0.1). Power is low (4 vs 4), and in "
              "Crick sex is confounded with sequencing run.",
    proc=PD_PCA)

add(quote="Labelling and isolation of neuronal nuclei in the two facilities was carried out using exactly the same "
          "protocol and reagents, except for the use of two different FACS sorters",
    fig="Methods (purification of neuronal nuclei)", dataset="GSE140291 (procedural)", scope="in scope",
    testable="no",
    evidence=(f"Context only: {nsig('comp_4')}; {nsig('comp_6')}; LRT_Facility {summ.loc['LRT_Facility','significant']} "
              f"genes padj<{PADJ}. Facility fully confounded with f_SeqRun (pca_factor_confounding.tsv)."),
    verdict="not testable here",
    rationale="This is a statement about procedure. The data show a large facility effect, but sorter, housing, diet "
              "and sequencing run cannot be separated.",
    proc=PD_NA)

NT = [
    ("we identified 122 CUEGs that are upregulated in colonic neurons of germ-free mice", "Results; Fig. 1c; Suppl. Table 2",
     "GSE140290 GF (Bern)", "No germ-free samples in GSE140291.", None),
    ("The differential expression along the gut of many SPF CUEGs, including those we analysed by in situ "
     "hybridization, was maintained in germ-free mice", "Results; Extended Data Fig. 2b", "GSE140290 GF + RNAscope",
     "No germ-free samples in GSE140291.", None),
    ("a similar expression of pan-neuronal and neuron-subtype markers in the myenteric plexus of SPF and germ-free mice",
     "Results; Extended Data Fig. 3a-f", "GSE140290 GF vs SPF + immunostaining", "No germ-free samples in GSE140291.", None),
    ("We identified 25 genes (which we term microbiota-dependent CUEGs)", "Results; Fig. 1d; Suppl. Table 3",
     "GSE140290 GF vs SPF colon (Bern)", "No germ-free samples in GSE140291.", None),
    ("RNAscope analysis confirmed the higher expression of Ahr, Prr5 and Fam20c in colonic neurons from SPF mice "
     "relative to germ-free mice", "Results; Fig. 1e", "RNAscope (GF vs SPF)", "Imaging; no germ-free samples here.", None),
    ("myenteric neurons in the colon of germ-free mice and antibiotic-treated mice had reduced levels of AHR transcripts",
     "Results; Figs. 1e, 2c-e; Extended Data Fig. 4a, m-r", "GSE140290 + RNAscope/immunostaining (GF, antibiotics)",
     "No germ-free or antibiotic samples here.", None),
    ("Among the 30 genes that showed the highest fold change with this treatment", "Results; Extended Data Fig. 5a",
     "GSE140292 AHR agonist (3MC, Crick)", "No 3MC-treated samples in GSE140291.",
     lambda: f"Context: {dfile('comp_3')}: Cyp1a1 baseMean={gl('comp_3','Cyp1a1').baseMean:.2f} (padj="
             f"{e(gl('comp_3','Cyp1a1').padj)}, independent filtering); {gstr('comp_3','Ahrr')}."),
    ("Kcnj12 was found among the top 30 microbiota-dependent CUEGs after marginal relaxation of the P-value criteria",
     "Results; Suppl. Table 3", "GSE140290 GF vs SPF", "No germ-free samples in GSE140291.",
     lambda: f"Context: {dfile('comp_3')}: {gstr('comp_3','Kcnj12')} (not colon-enriched in SPF neurons); "
             f"{dfile('comp_1')}: {gstr('comp_1','Kcnj12')} (neuron-enriched in colon)."),
    ("We also observed a correlation between Ahr and Kcnj12 expression in the enteric neurons of the colon of SPF mice",
     "Results; Extended Data Fig. 5k-m", "RNAscope (single-cell)",
     "This is a cell-level correlation; bulk data with n = 4 per group cannot test it.", None),
    ("showed significantly lower levels of Kcnj12 transcripts relative to eYFP-negative neurons",
     "Results; Fig. 2o-s", "Ahr KO (AhrEN-KO, RNAscope)", "No Ahr knockout samples in GSE140291.", None),
]
for q, fig, ds, why, ctx in NT:
    add(quote=q, fig=fig, dataset=ds, scope="out of scope (other dataset)", testable="no",
        evidence=(ctx() if ctx else "none (no GSE140291 comparison addresses this claim)"),
        verdict="not testable here", rationale=why, proc=PD_NA)

# guard rails: no verdict without a quote and (for tested claims) a read-back number
for i, c in enumerate(claims, 1):
    c["claim_id"] = f"C{i:02d}"
    assert c["quote"] and c["page_source"]
    if c["verdict"] != "not testable here":
        assert re.search(r"\d", c["evidence"]), c["claim_id"]
        assert c["testable"] in ("yes", "partly")
    assert len(c["quote"].split()) <= 30, c["claim_id"]

claims_df = pd.DataFrame([{
    "claim_id": c["claim_id"],
    "claim_as_stated (verbatim quote)": f"\u201c{c['quote']}\u201d",
    "page / figure source": c["page_source"],
    "dataset the claim rests on": c["dataset"],
    "scope": c["scope"],
    "testable_with_GSE140291": c["testable"],
    "re-analysis evidence (file [columns]: values)": c["evidence"],
    "verdict": c["verdict"],
    "rationale": c["rationale"],
    "processing differences relevant": c["proc"],
} for c in claims])
sex_ids = ", ".join(claims_df.loc[claims_df["claim_as_stated (verbatim quote)"].str.contains("male"), "claim_id"])

VERDICTS = ["supported", "partially supported", "not supported", "not testable here"]
vc = claims_df.verdict.value_counts().reindex(VERDICTS, fill_value=0)
ct = pd.crosstab(claims_df["testable_with_GSE140291"], claims_df.verdict).reindex(columns=VERDICTS, fill_value=0)
summary_rows = [{"item": f"verdict: {v}", "count": int(vc[v]), "note": ""} for v in VERDICTS]
summary_rows.append({"item": "total claims", "count": len(claims_df), "note": ""})
for t in ["yes", "partly", "no"]:
    if t in ct.index:
        for v in VERDICTS:
            if int(ct.loc[t, v]):
                summary_rows.append({"item": f"testable={t} / {v}", "count": int(ct.loc[t, v]), "note": ""})
summary_rows.append({"item": "", "count": "", "note": ""})
summary_rows += [
    {"item": "supported", "count": "", "note": "The re-analysis reproduces the testable part of the claim at padj<0.05 (or the stated PCA / sample property). For testable=partly, the rationale names the part that was not tested."},
    {"item": "partially supported", "count": "", "note": "The tested evidence agrees in direction but not in degree (e.g. number of genes, 'exclusively', facility-dependent)."},
    {"item": "not supported", "count": "", "note": "The tested evidence contradicts the claim."},
    {"item": "not testable here", "count": "", "note": "The claim rests on data that GSE140291 does not contain (GF, 3MC, Ahr KO, RNAscope, imaging) or is procedural."},
    {"item": "threshold", "count": "", "note": "padj < 0.05 (project rule). The paper's CUEG fold-change criterion appears only in the 254-gene claim, labelled as a mirror of the paper's criterion."},
    {"item": "key flags", "count": "", "note": f"Sex statements ({sex_ids}): the 4 Crick_2017 isolates are female-type by Xist/Y-gene expression. Dand5/Prr5 colon enrichment is Bern-only. Facility effect is large and confounded with sequencing run."},
    {"item": "scope", "count": "", "note": "Stand-alone evaluation; not part of the report book, html_local, the bioLOGIC website or the delivery folder."},
    {"item": "built", "count": "", "note": f"{datetime.now():%Y-%m-%d %H:%M} by scripts/bulkRNAseq-enteric-neuron/analysis/claims_review/build_claims_review.py"},
]
summary_df = pd.DataFrame(summary_rows)

# methods differences
vers_txt = open(f"{NFC}/nf_core_rnaseq_software_mqc_versions.yml").read()


def ver(tool):
    m = re.search(rf"^\s*{re.escape(tool)}:\s*'?([^'\n]+)'?\s*$", vers_txt, re.M)
    return m.group(1).strip() if m else "NA"


params_f = sorted(f for f in os.listdir(NFC) if f.startswith("params_") and f.endswith(".json"))[-1]
params = json.load(open(f"{NFC}/{params_f}"))
settings = json.load(open(f"{REPO}/design/GSE140291.analysis.settings.json"))
lib = settings.get("library", {})
methods_df = pd.DataFrame([
    ("Reference genome", "Ensembl GRCm38 (Methods)", f"Ensembl {settings['project']['genome_build']} ({params.get('fasta')})",
     "Different assembly; some gene models differ.", f"pipeline_info/{params_f}: fasta; settings: project.genome_build"),
    ("Annotation release", "Ensembl release-86 (paper Methods). The GEO processing text gives release-89 (per project conventions); the sources disagree",
     f"{settings['project']['annotation_release']} ({params.get('gtf')})",
     "Gene set and gene boundaries differ, so gene counts and test numbers differ.", f"pipeline_info/{params_f}: gtf"),
    ("Workflow", "custom (Crick BABS)", f"nf-core/rnaseq {ver('nf-core/rnaseq')}, Nextflow {ver('Nextflow')}",
     "", "pipeline_info/nf_core_rnaseq_software_mqc_versions.yml"),
    ("Trimming", "Trim Galore 0.4.2, q=20", f"Trim Galore {ver('trimgalore')} (as reported in the nf-core versions yml; nf-core defaults)", "Minor.",
     "versions yml: trimgalore"),
    ("Alignment / quantification", "STAR 2.5.2 + RSEM 1.3.0",
     f"STAR {ver('star')} + RSEM {ver('rsem')} (aligner={params.get('aligner')})",
     "Same method family, different versions.", "versions yml: star, rsem; params: aligner"),
    ("QC", "FastQC 0.11.5, RNA-SeQC 1.1.8", f"FastQC {ver('fastqc')} + nf-core QC / MultiQC", "None for DE.", "versions yml: fastqc"),
    ("Read length / layout", "75-bp single-end (Methods)", f"{lib.get('read_length')} single-end (FastQC)",
     "Same libraries; the paper rounds down.", "settings: library.read_length"),
    ("Strandedness", "not stated (Ovation RNA-Seq V2 / Ultralow V2)", str(lib.get("strandedness")),
     "", "settings: library.strandedness"),
    ("DE software", "DESeq2 1.14.1 (paper Methods). The analyst brief and project conventions cite 1.10 / 1.10.1, but the PDF Methods say 1.14.1",
     f"DESeq2 {dpar['DESeq2_version']} (R 4.5.0)", "Dispersion estimation and independent-filtering details changed between versions.",
     "deseq2_parameters.json: DESeq2_version"),
    ("DE test", "Wald (two-sided), BH, betaPrior=TRUE (Fig. 1 legend)",
     "Wald, BH, betaPrior=TRUE for comp_1..11; LRT ~condition vs ~1 for LRT_*", "Same test and shrinkage route.",
     "dge_summary.tsv: test, betaPrior, shrinkage_route"),
    ("Model / normalisation", "not stated (combined Crick + Bern for SPF CUEGs)",
     "~ condition; each comparison fitted on its own samples (normalizeAllSamplesTogether=FALSE); facility not modelled in comp_3",
     "Facility variance stays in the comp_3 residual.", "model.table.txt; dge_summary.tsv"),
    ("Count filter", "not stated", dpar["count_filter"], "Changes the number of genes tested.", "deseq2_parameters.json: count_filter"),
    ("Significance criterion", "CUEGs: log2FC > 1.5 and P < 0.05 (Fig. 1 legend)", "padj < 0.05, no log2FC cut-off",
     "Gene numbers differ by construction; the 254-gene claim shows both.", "deseq2_parameters.json: padj, log2fc_cut_off"),
    ("PCA", "not stated", dpar["pca"] + f" (n_top_variable_genes={dpar['n_top_variable_genes']})", "", "deseq2_parameters.json: pca"),
    ("Sample metadata (sex)", "Crick all male; Bern 2 M + 2 F (Methods)",
     f"From Xist/Y-gene expression: Crick {', '.join(crick_f)} female-type; Bern replicates {bern_reps['M']} male-type, {bern_reps['F']} female-type",
     f"See claims {sex_ids}.", "normalised_counts.tsv: Xist, Ddx3y, Eif2s3y, Uty, Kdm5d"),
], columns=["aspect", "original paper (Obata et al. 2020)", "this re-analysis", "relevance for the comparison", "source (this project)"])


# sources
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


used = ([PDF, f"{W}/dge_summary.tsv", f"{W}/pca_samples.tsv", f"{W}/pca_variance.tsv", f"{W}/pca_variance_attribution.tsv",
         f"{W}/pca_factor_confounding.tsv", f"{W}/normalised_counts.tsv", f"{W}/vst.tsv", f"{W}/deseq2_parameters.json"]
        + [f"{W}/dge/GSE140291.comp_{i}.dge.tsv" for i in range(1, 12)]
        + [f"{W}/dge/GSE140291.{k}.dge.tsv" for k in ["LRT_Facility", "LRT_Tissue", "LRT_Fraction"]]
        + [f"{REPO}/design/model.table.txt", f"{REPO}/design/GSE140291.analysis.settings.json",
           f"{NFC}/nf_core_rnaseq_software_mqc_versions.yml", f"{NFC}/{params_f}"])
role = {PDF: "Obata et al. 2020 Nature 578:284, doi:10.1038/s41586-020-1975-8: claims and quotes (pypdf full text incl. figure legends, Methods, Extended Data legends)"}
src_rows = [{"file": p, "role": role.get(p, "re-analysis evidence" if p.startswith(W) else "model / methods_differences"),
             "sha256": sha(p), "modified": datetime.fromtimestamp(os.path.getmtime(p)).strftime("%Y-%m-%d %H:%M")} for p in used]
src_rows.append({"file": "NOT used", "role": "Paper Supplementary Tables 1-3 and Source Data, GEO supplementary tables, outputs of earlier projects (254A, 194, 238, 292, 294)",
                 "sha256": "", "modified": ""})
src_rows.append({"file": "derived in this script", "role": "Neuronal-only PCA (16 eGFP+ samples) recomputed from vst.tsv with the main-analysis recipe (top 1000 variable genes, centred, not scaled); per-facility colon/SI ratios of normalised-count group means; sex calls (Xist > 1000 normalised counts = female-type; Y genes checked)",
                 "sha256": "", "modified": ""})
sources_df = pd.DataFrame(src_rows)

# write workbook
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

os.makedirs(OUTDIR, exist_ok=True)
with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    claims_df.to_excel(xw, sheet_name="claims", index=False)
    summary_df.to_excel(xw, sheet_name="summary", index=False)
    methods_df.to_excel(xw, sheet_name="methods_differences", index=False)
    sources_df.to_excel(xw, sheet_name="sources", index=False)

WIDTHS = {"claims": [9, 55, 26, 28, 16, 14, 85, 16, 60, 50], "summary": [36, 10, 110],
          "methods_differences": [24, 45, 55, 45, 40], "sources": [95, 60, 66, 17]}
VFILL = {"supported": "C6EFCE", "partially supported": "FFEB9C", "not supported": "FFC7CE", "not testable here": "D9D9D9"}
wb = load_workbook(OUT)
for ws in wb.worksheets:
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    for i, w in enumerate(WIDTHS[ws.title], 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    for row in ws.iter_rows():
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical="top")
    for cell in ws[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="1F4E78")
    if ws.title == "claims":
        vcol = [c.column for c in ws[1] if c.value == "verdict"][0]
        for r_ in range(2, ws.max_row + 1):
            c = ws.cell(r_, vcol)
            c.fill = PatternFill("solid", fgColor=VFILL[c.value])
wb.save(OUT)

print("written", OUT)
print("claims", len(claims_df))
print(vc.to_string())
print(ct.to_string())

---
name: bulkRNAseq-coverageplot-preprocessing
description: "Per-gene read coverage from the BAM files of a paired-end bulk RNA-seq run, ready for IGV-style figures and exon-level questions: strand-specific fragment coverage per base (aligned blocks only), exon-bin fragment counts, splice-junction counts and the DESeq2 size factors of the main analysis, written as compact per-gene .rds and long .tsv files. Includes the module renv (Bioconductor Rsamtools/GenomicAlignments/rtracklayer linked from the shared renv cache) and the Slurm runners. Load when a project needs coverage plots, exon-level checks of a knockout or splicing, or any per-exon / per-junction read count."
---

# Coverage preprocessing (bulk RNA-seq)

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: `templates/run_coverage_preprocessing.sh` (renv set-up `templates/setup_renv_coverage.sh`). The sandbox / login node only edits files, looks up metadata and submits / polls jobs.

## Trigger

Fire when a bulk RNA-seq project asks for read-coverage (genome-browser style) plots of selected genes, for
an exon-level check of a conditional allele, or for per-exon / per-junction counts that the gene-level
count table cannot give. It is the first of up to three modules:

| module | role | needs |
|---|---|---|
| `bulkRNAseq-coverageplot-preprocessing` (this) | BAM -> coverage, exon bins, junctions, size factors | BAMs, GTF, main-analysis normalised counts |
| `bulkRNAseq-coverageplot-plotting` | figures + the coverage book | this module's outputs |
| `bulkRNAseq-coverageplot-knockout-efficiency` (optional) | knockout level per sample of an exon-deletion allele | both modules above |

## Why This Exists

A gene count sums all exons. When an allele removes only some exons, or isoforms differ in a few exons, the
gene count hides the effect (on an earlier knockout project the gene-level change of the target was small while the
deleted exons lost ~60% of their coverage). Base-level coverage, exon-bin counts and junction counts recover it. Computing them directly
from the BAMs, rather than from pipeline bigWigs, keeps strand, normalisation and counting unit under control.

## Inputs

| input | where |
|---|---|
| coordinate-sorted, indexed BAMs, one per sample, named `<sample.id><bam_suffix>` | nf-core/rnaseq `star_rsem/<sample>.markdup.sorted.bam` (skill `bulkRNAseq-main-locate-input-data`) |
| GTF of the alignment | same release as the counts (settings record) |
| design table | `design/design.table.txt` (`sample.id`, `sample.group`, factors) |
| raw and DESeq2-normalised counts | `data/rsem.count.txt`, `workdir/<main>/normalised_counts.tsv` |
| library type | settings record (`strandedness`, read length); nf-core infers strandedness |

All parameters go into `analysis/<NN_coverage_plots>/coverage_settings.yaml` (template in `templates/`).

## Counting rules (fixed - state them in the methods)

1. **Unit = fragment.** Read pairs (`readGAlignmentPairs`), proper pairs only; secondary, supplementary,
   QC-fail and unmapped excluded; duplicates **kept** (they are kept in the gene counts too).
2. **Strand.** Only fragments from the gene's strand. Reverse-stranded (dUTP/TruSeq) libraries: read 1 is
   antisense, so `strandMode = 2` (pair strand = read 2 strand). Forward-stranded: `strandMode = 1`.
   Unstranded: do not filter (and say so in every legend). Check: >95% of fragments in a locus should be on
   the gene strand (`pairs_sense / pairs_locus` in `fragment_counts.tsv`; an earlier project, target gene and Gapdh: 0.976-0.992 over 21 samples).
3. **Coverage** = per base, over the merged aligned blocks of both mates (`reduce(grglist(pairs))`), so a base
   covered by both mates counts once; introns (CIGAR N) and the unsequenced insert are not covered.
   No smoothing, no read extension.
4. **Normalisation** = divide by the DESeq2 size factor of the main analysis. Size factors are not always
   saved: recover them as the per-sample median of raw / normalised counts over genes with raw >= 10
   (`cov_size_factors`). The tracks are then on the scale of the normalised counts of the report.
5. **Exon bins** = `disjoin()` of all annotated exons of the gene; each bin lists the transcripts containing
   it. A fragment counts once per bin it overlaps with an aligned base.
6. **Junctions** = CIGAR N gaps, counted once per fragment (`unique(junctions(pairs))`), keyed by the first and
   last intronic base.
7. **Locus** = gene +/- max(1 kb, 5% of gene length).

## Workflow

1. Settings: fill `coverage_settings.yaml` (genes with role and a one-line note; library block from the
   settings record). Confirm the gene list with the analyst.
2. Module renv (Slurm, once): `templates/setup_renv_coverage.sh`. Library at
   `analysis/<module>/renv/library/R-4.5/x86_64-pc-linux-gnu`, **every package a symlink into the shared cache**
   `.../reference_data/renv/cache/v5/R-4.5/x86_64-pc-linux-gnu`:
   `RENV_PATHS_CACHE=<cache root>`, `RENV_PATHS_PREFIX_AUTO=FALSE` (the image's default adds a
   `linux-ubuntu-jammy/` prefix - a different, wrong cache), `RENV_CONFIG_CACHE_SYMLINKS=TRUE`,
   `.libPaths(c(lib, .Library))`, only priority-"base" packages count as provided, `renv::install(...,
   project = <module>)`, assert all entries link into the cache, then `renv::snapshot()` to
   `analysis/<module>/renv.lock`. The book uses it through `R_LIBS_USER` (no `renv::activate`).
3. Copy `scripts/coverage_functions.R` and `scripts/run_coverage_preprocessing.R` to `analysis/<module>/R/`.
4. Run `templates/run_coverage_preprocessing.sh [GENE ...]` (Slurm, 16 cores, ~90 s per gene for 21 BAMs).
5. Check `fragment_counts.tsv` (strand fraction) and `size_factors.tsv` before plotting.

## Outputs (`workdir/<module>/`)

| file | content |
|---|---|
| `size_factors.tsv` | sample, size_factor |
| `gene_models.rds` | GTF records (genes, exons with transcript/exon ids, biotypes, tags) |
| `coverage/<gene>.coverage.rds` | list: symbol, gene, locus, exons, bins, size_factors, raw per-base coverage (`Rle` per sample), settings |
| `exon_bin_counts.tsv` | gene, bin, coordinates, transcripts, sample, raw count, normalised |
| `junction_counts.tsv` | gene, chr, intron_start, intron_end, sample, raw count, normalised |
| `fragment_counts.tsv` | gene, sample, fragments in locus (both strands), on the gene strand |
| `run_info.json` | genes, samples, R / package versions, container |

## Gotchas

- Bioconductor versions: Rsamtools / GenomicAlignments / rtracklayer of one Bioconductor release need the
  matching GenomicRanges / Biostrings; do not mix them into a main-analysis library of another release - give
  the module its own library (earlier project: main Bioc 3.21, module Bioc 3.22).
- `window()` on an `Rle` is `S4Vectors::window`, not `IRanges::window` (all samples fail otherwise).
- XML from source fails in the r450 image (conda's `xml2-config` on PATH, wrong libxml2): link the cached build
  (`renv::install("XML@<cached version>")`) and put `/usr/bin` first on PATH for source builds.
- Inside a single-quoted `Rscript -e '...'` block no apostrophe may appear, comments included.
- One `singularity exec` per Slurm job (Singularity 3.6.4 squashfs "file exists" on the second).
- Gene-level and coverage-based numbers differ: RSEM assigns multi-mapping reads and counts no intronic reads;
  compare shapes and ratios, not absolute levels.

## Safety

Read-only on BAMs, GTF and data/; writes only to `workdir/<module>/` and the module folder.

---
name: bulkRNAseq-coverageplot-knockout-efficiency
description: "Optional add-on to the coverage module: estimate, per sample, how much of a conditional exon-deletion allele has recombined, from bulk RNA-seq reads - retained- versus deleted-exon coverage, retained versus deleted splice junctions, and reads of a reporter/transgene (e.g. eGFP) found among the unmapped reads; knockout fraction relative to matched controls, a non-targeted negative-control gene, concordance of the readouts and the dilution caveat of whole-tissue RNA. Deployed as an optional chapter set of the coverage book, switched on by a `knockout:` block in coverage_settings.yaml. Load only for projects with a conditional (floxed / inverted) allele whose recombination removes defined exons."
---

# Knockout efficiency from RNA-seq coverage

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: `templates/run_transgene_reads.sh` (figures via `bulkRNAseq-coverageplot-plotting/templates/render_coverage_book.sh`). The sandbox / login node only edits files, looks up metadata and submits / polls jobs.

## Trigger

Fire when a project uses a conditional allele that removes (or inverts away) defined exons and the analyst
wants to know how far the knockout went in each sample. Needs the allele description from the lab (which
exons go, what is added, which samples are Cre-negative), the coverage module of the project
(`bulkRNAseq-coverageplot-preprocessing`, then `bulkRNAseq-coverageplot-plotting`) and its outputs.
Do not fire for whole-gene knockouts with no residual transcript (use the gene-level counts) or for
knockdowns (siRNA/shRNA).

## Why This Exists

Conditional alleles often keep part of the gene transcribed (here exons 1-4 spliced into eGFP), so the gene
count barely moves even when recombination is substantial; the main analysis can then wrongly suggest a weak
knockout. The exon structure of the reads tells the real story, and three independent within-sample readouts
make the estimate robust to library size and to the overall expression level of the gene.

## Ask first (record the answers in `coverage_settings.yaml`, `knockout:` block - template `templates/knockout_settings.yaml`)

1. Allele name and reference (doi); which exons are removed, what is added (reporter, cassette); in which
   cells Cre acts (tissue specificity, induction).
2. Which samples are Cre-negative controls (sample-group prefix) and whether controls must be matched within a
   factor (reproductive state, time point) - `stratify_by`.
3. Exon numbering: find the Ensembl transcript whose exons match the lab's numbering (list exons and CDS of
   the CCDS transcripts from the GTF) and confirm it with the analyst - `reference_transcript`.
4. Reporter sequence, if any: fetch the coding sequence from its GenBank record (e.g. pEGFP-N1, U55762.1,
   CDS 679..1398 for eGFP) into `analysis/<module>/reference/` with the accession in the FASTA header.

## Readouts (per sample)

| readout | definition | why |
|---|---|---|
| exon ratio | mean coverage over `deleted_exons` / mean coverage over `retained_exons` | the recombined mRNA keeps the retained exons |
| junction ratio | fragments splicing `junction_deleted` / fragments splicing `junction_retained` | recombined transcripts lose the junction into the first deleted exon |
| transgene reads | reads containing any k-mer (k = 25, both strands, exact) of the reporter CDS among the **unmapped** reads (`count_transgene_reads.R`); also per unit of retained-exon coverage | the reporter is absent from the reference genome; Cre-negative samples should have ~0 |
| knockout fraction | 1 - ratio / mean(ratio of the controls of the same stratum), for exon and junction ratios | 0 = like controls, 1 = no deleted-exon transcripts left |

Leave out alternative first exons from `retained_exons` and alternative terminal exons from `deleted_exons`;
they vary with isoform use, not recombination. A one-read sanity check that the junction is real: reads
soft-clipped exactly at the end of the last retained exon whose clipped sequence starts the reporter CDS
(example: `ATGGTGAGCAAGGGC`, the eGFP CDS start, after the last retained exon).

## Negative control

The same calculation on a non-targeted housekeeping gene (`ko_control_spec()`: reference = CCDS protein-coding
transcript with most exons; first half of its exons "retained", second half "deleted"). Its knockout fraction
must sit near 0 in every group; report the group means and SDs.

## Deployment in the coverage book (modular)

1. Append the `knockout:` (and `transgene:`) blocks to `coverage_settings.yaml`.
2. Copy `scripts/knockout_estimate.R` and `scripts/count_transgene_reads.R` to `analysis/<module>/R/`, the
   reporter FASTA to `analysis/<module>/reference/`.
3. Run the transgene count (`templates/run_transgene_reads.sh`, Slurm 8 cores / 96 GB; 30-60 min for ~20
   BAMs with 15-30 M unmapped reads each). Output `workdir/<module>/transgene_reads.tsv`.
4. Add the chapter `NN_<gene>_knockout.qmd` (generic example `examples/02_gene_knockout.qmd`, filled-in settings layout `examples/example.knockout_settings.yaml`) to `_quarto.yml` (render list and
   sidebar). `Coverage_Plots.qmd` shows the allele section only when the `knockout:` block exists. Without the
   block, none of these files or jobs are needed and the coverage book stands alone.
5. Highlight the deleted exons in the gene's coverage figures (`highlight =`) and add the per-exon KO/control
   ratio table (coverage chapter of the plotting skill).

## Chapter content (fixed order)

1. How the level is estimated (the three readouts, the formula, what 0 and 1 mean).
2. Figure: knockout fraction per sample (exon and junction panels) + transgene reads, by group.
3. Table: per-sample readouts (coverages, ratios, junction counts, transgene reads raw / normalised / per
   retained coverage, knockout fractions) with xlsx download; group summary table (mean, SD, range).
4. Figure: concordance of the readouts in the Cre-positive samples (Pearson r in the panel titles).
5. Negative control gene.
6. Interpretation with numbers computed in the chapter, and the caveats below.

## Caveats (always state)

- The knockout fraction is a fraction of the gene's transcripts in the sequenced **tissue**. Transcripts from
  cells without Cre (other cell types, escapers) dilute it: it is a lower bound for recombination in the target
  cells, and differences between conditions can reflect cell composition as well as recombination.
- Recombined transcripts may have a different stability from wild-type ones (reporter 3' end, NMD); the exon
  ratio measures transcripts, not cells or protein.
- Transgene k-mer counting finds reads that are unmapped; reads soft-clipped into the reporter but mapped are
  not counted, so transgene counts are a relative, not an absolute, measure.
- The gene-level DE result for the targeted gene is not a knockout readout when retained exons are still
  expressed - say so wherever the gene-level number appears.

## Gotchas

- Ensembl exon numbering differs between transcripts of the same gene; always name the reference transcript.
- `stratify_by` with a single control per stratum gives no spread for the controls - report it.
- Control samples with transgene reads > background point to mislabelled genotypes or index hopping; flag them.

## Safety

Read-only on BAMs; writes only to `workdir/<module>/` and the module folder.

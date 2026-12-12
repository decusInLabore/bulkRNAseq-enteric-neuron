# GSE140291-project-conventions

House rules / project skill for project GSE140291: re-analysis of GEO GSE140291 (bulk RNA-seq of enteric neurons
and non-neuronal cells, colon and small intestine, Crick vs Bern facility; Obata et al. 2020, Nature 578:284;
Pachnis lab, Yuuki Obata). Load at the start of every conversation in this project.

Project folder `/nemo/stp/babs/working/boeings/projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis`
(renamed 2026-12-12; the Ahr WT vs mutant analysis of the earlier name moved to the next project). Repo
`scripts/bulkRNAseq-enteric-neuron` (GitHub `decusInLabore/bulkRNAseq-enteric-neuron`).

Content = project rules (plan first, confirm the plan with the analyst) + the bulk RNA-seq base approach for this
project (32 samples, Facility x Tissue x Fraction, n = 4; contrasts `comp_1`..`comp_11` + `LRT_Facility`,
`LRT_Tissue`, `LRT_Fraction`; `f_SeqRun` recorded, not modelled; naming `sample.id` = GEO title, `sampleID` = SRR run;
output paths with the GSE140291 prefix) + the module list in run order + the decisions still open (`ASK`: genome answered 2026-12-12 as GRCm39 release-105;
release, DE thresholds, bioLOGIC, colours, delivery folder, manuscript details). Rules: `SKILL.md`.

| file | purpose |
|---|---|
| `SKILL.md` | the rules |
| `scripts/design_txt_to_yaml.py` | converts the base design sheet into the design yaml + sample sheet |
| `templates/design.yaml.template` | design file layout (values to confirm are marked `ASK`) |
| `templates/samples.csv.template` | sample sheet layout |
| `templates/analysis_section.qmd.template` | skeleton of an analysis section |
| `examples/GSE140291.base.data.example.txt` | example base sheet (32 rows: GEO title, SRR, GSM, LIMS id, factors, LRT, comp_1..11) |
| `examples/GSE140291.design.yaml`, `examples/GSE140291.samples.csv` | generated from the example base sheet |

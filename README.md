# Microarray analysis pipeline — MSC to hiPSC

Starts from raw CEL files and produces every publication-ready figure.
The syntax of all ten scripts has been checked in R and the driver has been tested. The analysis itself
was not run here, because the data were not available.

## Run in three commands

```bash
cd analysis
Rscript install.R        # once, about 20–60 minutes
Rscript run_all.R        # the whole pipeline
```

Run a subset:

```bash
Rscript run_all.R 01 02 03
```

Each step writes its own log to `logs/`. If a step fails, the others are not stopped, and at the
end a summary table shows what succeeded and what did not.

If `install.R` cannot install a package, you are usually missing a system library. It prints the
required `apt-get` command itself.

## Structure

```
analysis/
├── install.R                       install all packages
├── run_all.R                       run the whole pipeline with logs and summary
├── R/
│   ├── 00_setup.R                  configuration, figure theme, colour palette
│   ├── 01_qc_normalise.R           read CEL, QC, RMA, batch check        → Fig S1
│   ├── 02_dge.R                    limma, volcano, PCA, heatmap          → Figure 1
│   ├── 03_enrichment.R             GSEA, GSVA, signature scores          → Figure 2
│   ├── 04_tf_activity.R            TF and pathway activity (decoupleR)   → Figure 3
│   ├── 09_build_public_cohort.R    search and download GEO series        → Fig S3
│   ├── 05_wgcna_public.R           WGCNA + module preservation           → Figure 4
│   ├── 06_machine_learning.R       nested CV, null model, external ROC   → Figure 5
│   ├── 07_singlecell_projection.R  signature projection on a single-cell atlas → Figure 6
│   └── 08_assemble_figures.R       panel inventory and completeness check
├── data/        ← data go here
├── results/     ← tables, models, sessionInfo
├── figures/     ← PDF, TIFF and PNG at 600 dpi
└── logs/        ← log of each step
```

The run order deliberately puts 09 before 05 and 06, because those two need the public cohort.

## What you need to provide

### 1. CEL files → `data/CEL/`

If you have no CEL files and only a TAC-normalised matrix, skip step 01, build an
`ExpressionSet` yourself and save it to `results/eset_rma.rds`. But start from CEL if you
can: TAC processing is not reproducible and reviewers will ask.

### 2. `data/design.csv`

```csv
file,sample,group,donor,clone,batch
MSC_D1.CEL,MSC_D1,MSC,D1,,1
iPSC_D1_c1.CEL,iPSC_D1_c1,hiPSC,D1,c1,1
```

The `donor` column matters. If each hiPSC line was derived from a known MSC donor, script 02
fits a paired model automatically, which with small n raises statistical power considerably.

### 3. `data/public_cohorts.csv`

This file is empty and you must fill it in yourself. Script 09 produces a candidate list in
`data/geo_candidates.csv`, and a short hand-curated list is provided in
`data/geo_shortlist.csv`.

**Open every accession in GEO before using it** and confirm the platform, sample count, and which
samples are somatic and which are pluripotent. A wrong group label ruins all downstream
analysis.

```csv
gse,role,somatic_regex,pluripotent_regex,meta_field
GSE224698,network,fibroblast|HDF,iPSC|ESC|hPSC,title
GSE310818,network,fibroblast|somatic,iPSC,title
GSE242158,validation,fibroblast,iPSC,title
```

- `role = network` → used to build the WGCNA network.
- `role = validation` → external test set for the machine-learning model. Without at least one
  series with this role, the external ROC panel is not produced, and that is the panel reviewers want.

Shortlist, all human and all requiring verification:

| GSE | n | What it is |
| --- | --- | --- |
| GSE310818 | 81 | human somatic cell reprogramming to iPSC, RNA-seq |
| GSE224698 | 69 | human dermal fibroblasts versus pluripotent cells, array |
| GSE287612 | 53 | chemical reprogramming, bulk RNA-seq subseries |
| GSE224850 | 168 | reprogramming to naive pluripotency, largest series |
| GSE159297 | 112 | transient naive reprogramming, includes parental somatic cells |
| GSE242158 | 47 | KLF7 as a general inducer of pluripotency |
| GSE125632 | 20 | primary MSC versus iPSC-derived MSC |

### 4. Single-cell atlas → `data/sc_reprogramming.rds`

A Seurat object. Options: GSE150311 (fibroblast to primed and naive), GSE242423
(joint scRNA and scATAC), GSE182158 (MSC atlas).

## One design decision you should know about

The code deliberately **does not merge** your arrays and public RNA-seq **into a single matrix** for
WGCNA. Even after ComBat, the platform effect dominates. Instead:

- The network is built on the public RNA-seq cohort, where n is sufficient.
- Your arrays are an independent test set for `modulePreservation`.
- Your arrays remain the discovery set for differential expression.

This is statistically cleaner and also makes a stronger story for reviewers.

## Other methodological decisions to state in the Methods

- RMA from raw CEL, not TAC output.
- RLE and NUSE as probe-level QC, not just boxplots.
- PCA coloured by batch, to answer the question reviewers will certainly ask.
- Paired model with `duplicateCorrelation` when the donor is known.
- GSEA on the full list ranked by the t statistic, not an over-representation test on a cut-off list.
- TF activity with decoupleR instead of a bare PPI network.
- Feature filtering inside the resampling loop, not on the whole dataset.
- Null model with permuted labels, and testing on an external cohort.

## What this pipeline deliberately does not do

- **Mfuzz / time-series clustering.** There is no time series in your data. Producing nine temporal
  clusters from two groups is fabricating data. If you sample days 0, 3, 7, 14 and 21,
  this section can be added.
- **Mantel test.** It is for distance matrices in ecology and does not apply here.
- **m6A claims.** METTL3, METTL14 and YTHDF in your network came from STRING, not from your data.
  Without MeRIP-seq or at least an m6A dot blot, these statements should be removed.
- **Spatial transcriptomics.** Cells cultured in a dish have no spatial architecture.

## Update, 18 December 2026

- `R/01_qc_normalise.R` fixed: for these Clariom S files, `oligo::rma()` must be called without the `target` argument.
- The real analysis was run on all 14 arrays. Results are in `results/` and figures in `figures/`.
- External validation on GSE242158 and single-cell projection on GSE242423 were done.
- Full rewritten manuscript: `/mnt/project-files/manuscript/MSC-hiPSC_manuscript_v2.docx`

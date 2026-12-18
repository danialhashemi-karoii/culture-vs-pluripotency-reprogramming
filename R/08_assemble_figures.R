## 08_assemble_figures.R -------------------------------------------------------
## Compose the multi-panel main figures at journal column widths and write a
## figure manifest. Run after scripts 01-07.
## -----------------------------------------------------------------------------
source("R/00_setup.R")
suppressPackageStartupMessages(library(patchwork))

## Panels saved as PDF by ComplexHeatmap are assembled in the layout program
## (Illustrator / Inkscape / Affinity), not here. Keeping the vector panels
## separate is deliberate: journals ask for editable vector art, and
## re-rasterising a heatmap to glue it into a grid loses that.

manifest <- tibble::tribble(
  ~figure, ~panel, ~file, ~caption_point,
  "Figure 1", "A", "Fig1AB_volcano_PCA",
  "Differential expression between MSC and hiPSC; genes discussed in the text are labelled.",
  "Figure 1", "B", "Fig1AB_volcano_PCA",
  "Principal component analysis on the 2,000 most variable genes.",
  "Figure 1", "C", "Fig1C_sample_correlation",
  "Spearman correlation between samples; replicates group with their condition.",
  "Figure 1", "D", "Fig1D_top_DEG_heatmap",
  "Row-scaled expression of the 50 differentially expressed genes with the largest fold change.",

  "Figure 2", "A", "Fig2A_GSEA_hallmark_reactome",
  "GSEA on the full ranked gene list; normalised enrichment scores, FDR < 0.05.",
  "Figure 2", "B", "Fig2B_enrichment_curve",
  "Running enrichment score for the pathway the argument rests on.",
  "Figure 2", "C", "Fig2C_GSVA_hallmark",
  "Per-sample Hallmark pathway activity, showing agreement between replicates.",
  "Figure 2", "D", "Fig2D_signature_scores",
  "Curated pluripotency, mesenchymal and inflammatory signature scores per sample.",

  "Figure 3", "A", "Fig3A_TF_activity",
  "Transcription factor activity inferred from CollecTRI regulons.",
  "Figure 3", "B", "Fig3B_pathway_activity",
  "PROGENy pathway activity; asterisks mark FDR < 0.05.",
  "Figure 3", "C", "Fig3C_TF_activity_per_sample",
  "Per-sample TF activity for the top regulators.",
  "Figure 3", "D", "Fig3D_activity_vs_expression",
  "TF activity against the TF's own fold change; regulators active without being differentially expressed sit off the diagonal.",

  "Figure 4", "A", "Fig4A_module_dendrogram",
  "Co-expression modules from topological overlap dissimilarity.",
  "Figure 4", "B", "Fig4B_module_trait",
  "Module eigengene correlation with the hiPSC state; correlation and p-value per cell.",
  "Figure 4", "C", "Fig4C_module_membership",
  "Module membership against gene significance for the module most associated with pluripotency.",
  "Figure 4", "D", "Fig4D_module_preservation",
  "Module preservation Zsummary in an independent cohort; Z > 10 is strong preservation.",

  "Figure 5", "A", "Fig5A_null_model",
  "Cross-validated AUC with true and permuted labels.",
  "Figure 5", "B", "Fig5BC_lasso",
  "Partial likelihood deviance against log lambda, 10-fold inner cross-validation.",
  "Figure 5", "C", "Fig5BC_lasso",
  "Coefficient trajectories for the selected genes.",
  "Figure 5", "D", "Fig5D_rf_importance",
  "Random forest variable importance, as a model-independent check on the LASSO selection.",
  "Figure 5", "E", "Fig5E_external_ROC",
  "ROC in an external GEO cohort not used for training, with the 95% confidence interval.",

  "Figure 6", "A", "Fig6A_umap_stage",
  "Public single-cell reprogramming atlas, coloured by published stage.",
  "Figure 6", "B", "Fig6B_umap_signature_scores",
  "The bulk signatures scored per cell.",
  "Figure 6", "C", "Fig6C_signature_along_trajectory",
  "Signature score along pseudotime, which is where the stage-specific claim is actually supported.",
  "Figure 6", "D", "Fig6D_hub_gene_expression",
  "Expression of the hub genes in the same atlas.",
  "Figure 6", "E", "Fig6E_fraction_reaching_pluripotency",
  "Fraction of cells per stage above the 90th-percentile hiPSC score: the heterogeneity measure bulk arrays cannot give.",

  "Supplementary", "S1", "FigS1_probe_level_QC",
  "RLE and NUSE per array.",
  "Supplementary", "S1b", "FigS1b_intensity_distributions",
  "Intensity distributions before and after RMA.",
  "Supplementary", "S1c", "FigS1c_PCA_by_batch",
  "PCA coloured by group and shaped by batch, showing the separation is not a batch effect.",
  "Supplementary", "S2", "FigS2_soft_threshold",
  "Scale-free topology fit and mean connectivity against soft-threshold power."
)

readr::write_csv(manifest, file.path(DIR_RES, "figure_manifest.csv"))

missing <- manifest |>
  dplyr::distinct(file) |>
  dplyr::mutate(exists = file.exists(file.path(DIR_FIG, paste0(file, ".pdf")))) |>
  dplyr::filter(!exists)

if (nrow(missing)) {
  message("not yet generated:\n", paste0("  - ", missing$file, collapse = "\n"))
} else {
  message("all panels present in ", DIR_FIG)
}

write_session_info("08_assemble")

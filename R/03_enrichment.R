## 03_enrichment.R -------------------------------------------------------------
## GSEA on the full ranked gene list (not an over-representation test on a
## truncated DEG list), GSVA per-sample pathway scores, and pluripotency scoring.
## Output: Figure 2.
## -----------------------------------------------------------------------------
source("R/00_setup.R")

suppressPackageStartupMessages({
  library(fgsea); library(msigdbr); library(GSVA); library(clusterProfiler)
  library(enrichplot); library(org.Hs.eg.db); library(ComplexHeatmap)
  library(circlize); library(Biobase)
})

eset <- readRDS(file.path(DIR_RES, "eset_rma.rds"))
deg  <- read_csv(file.path(DIR_RES, "deg_table.csv"), show_col_types = FALSE)

## ---- 1. ranked list -------------------------------------------------------------
## Rank by the moderated t statistic. It carries both effect size and precision,
## which is why it beats ranking by fold change alone with small n.
ranks <- deg |>
  dplyr::filter(!is.na(t)) |>
  dplyr::arrange(dplyr::desc(t)) |>
  { \(d) setNames(d$t, d$gene) }()

## ---- 2. gene set collections ------------------------------------------------------
collections <- list(
  Hallmark = msigdbr(species = SPECIES, collection = "H"),
  GO_BP    = msigdbr(species = SPECIES, collection = "C5", subcollection = "GO:BP"),
  Reactome = msigdbr(species = SPECIES, collection = "C2", subcollection = "CP:REACTOME"),
  TFT      = msigdbr(species = SPECIES, collection = "C3", subcollection = "TFT:GTRD")
)
to_list <- function(df) split(df$gene_symbol, df$gs_name)

gsea_res <- lapply(names(collections), function(nm) {
  res <- fgseaMultilevel(pathways = to_list(collections[[nm]]),
                         stats = ranks, minSize = 15, maxSize = 500,
                         nPermSimple = 10000)
  res$collection <- nm
  res
}) |> dplyr::bind_rows() |> dplyr::arrange(padj)

readr::write_csv(
  dplyr::mutate(gsea_res, leadingEdge = vapply(leadingEdge, paste, "",
                                               collapse = ";")),
  file.path(DIR_RES, "gsea_results.csv"))

## ---- 3A. GSEA bar plot --------------------------------------------------------------
top_sets <- gsea_res |>
  dplyr::filter(collection %in% c("Hallmark", "Reactome"), padj < 0.05) |>
  dplyr::group_by(sign = sign(NES)) |>
  dplyr::slice_max(abs(NES), n = 10) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    label = pathway |>
      stringr::str_remove("^(HALLMARK|REACTOME)_") |>
      stringr::str_replace_all("_", " ") |>
      stringr::str_to_sentence(),
    label = forcats::fct_reorder(label, NES))

p_gsea <- ggplot(top_sets, aes(NES, label, fill = NES > 0)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c(`TRUE` = PAL_DIR[["Up"]],
                               `FALSE` = PAL_DIR[["Down"]]),
                    guide = "none") +
  labs(x = "Normalised enrichment score (hiPSC vs MSC)", y = NULL) +
  theme(axis.text.y = element_text(size = 6))
save_fig(p_gsea, "Fig2A_GSEA_hallmark_reactome", width = 110, height = 95)

## ---- 3B. enrichment curve for the headline set -----------------------------------
## One curve, for the set the paper's argument rests on. Pick it by name.
focus <- grep("RNA_BINDING|MRNA_METABOLIC|STEM_CELL", names(to_list(collections$GO_BP)),
              value = TRUE)[1]
if (!is.na(focus)) {
  p_curve <- plotEnrichment(to_list(collections$GO_BP)[[focus]], ranks) +
    labs(title = stringr::str_replace_all(stringr::str_remove(focus, "^GOBP_"), "_", " "),
         x = "Rank in ordered gene list", y = "Enrichment score") +
    theme_pub()
  save_fig(p_curve, "Fig2B_enrichment_curve", width = 85, height = 55)
}

## ---- 4. GSVA: per-sample pathway activity ------------------------------------------
## This turns pathways into a per-sample score, so the heatmap shows whether every
## replicate agrees - the reviewer's real question about a small-n study.
gsva_sets <- to_list(collections$Hallmark)
gsva_par  <- gsvaParam(exprData = exprs(eset), geneSets = gsva_sets,
                       kcdf = "Gaussian", minSize = 10)
gsva_mat  <- gsva(gsva_par, verbose = FALSE)

keep_rows <- head(order(matrixStats::rowSds(gsva_mat), decreasing = TRUE), 25)
gsva_plot <- gsva_mat[keep_rows, ]
rownames(gsva_plot) <- rownames(gsva_plot) |>
  stringr::str_remove("^HALLMARK_") |>
  stringr::str_replace_all("_", " ") |>
  stringr::str_to_sentence()

ha <- HeatmapAnnotation(
  Group = pData(eset)$group, col = list(Group = PAL_GROUP),
  simple_anno_size = unit(2.5, "mm"),
  annotation_name_gp = grid::gpar(fontsize = 6))

pdf(file.path(DIR_FIG, "Fig2C_GSVA_hallmark.pdf"),
    width = 110 / 25.4, height = 95 / 25.4)
draw(Heatmap(gsva_plot, name = "GSVA score",
             col = colorRamp2(c(-0.8, 0, 0.8),
                              c("#2471A3", "#F7F7F7", "#C0392B")),
             top_annotation = ha, column_split = pData(eset)$group,
             row_names_gp = grid::gpar(fontsize = 6),
             column_names_gp = grid::gpar(fontsize = 6),
             show_column_dend = FALSE,
             heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 7),
                                         labels_gp = grid::gpar(fontsize = 6))),
     merge_legend = TRUE)
dev.off()

## ---- 5. pluripotency and mesenchymal signature scores ---------------------------
## Curated marker sets. Replace or extend with sets from the papers you cite;
## the point is to score each sample, not to assert the markers.
sig <- list(
  Core_pluripotency = c("POU5F1", "NANOG", "SOX2", "LIN28A", "LIN28B", "DNMT3B",
                        "SALL4", "ZFP42", "TDGF1", "DPPA4", "TERT", "L1TD1"),
  Naive_pluripotency = c("KLF17", "DNMT3L", "DPPA3", "DPPA5", "KLF4", "TFCP2L1"),
  MSC_identity      = c("NT5E", "ENG", "THY1", "PDGFRB", "COL1A1", "COL1A2",
                        "DCN", "LUM", "FN1", "VIM", "RUNX2"),
  Inflammatory      = c("STAT1", "IL1B", "CSF1", "CD68", "B2M", "HMOX1", "CCL2",
                        "MMP2", "MMP9", "ICAM1"),
  RNA_binding_hub   = c("HMGA2", "IGF2BP1", "IGF2BP2", "IGF2BP3", "METTL3",
                        "METTL14", "YTHDF1", "YTHDF2", "LIN28B")
)
sig <- lapply(sig, intersect, rownames(eset))

score_mat <- gsva(gsvaParam(exprs(eset), sig, kcdf = "Gaussian", minSize = 3),
                  verbose = FALSE)

score_df <- as.data.frame(t(score_mat)) |>
  rownames_to_column("sample") |>
  pivot_longer(-sample, names_to = "signature", values_to = "score") |>
  left_join(as_tibble(pData(eset), rownames = "sample"), by = "sample") |>
  mutate(signature = stringr::str_replace_all(signature, "_", " "))

p_sig <- ggplot(score_df, aes(group, score, fill = group)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.3) +
  geom_jitter(width = 0.12, size = 0.7, colour = "grey20") +
  facet_wrap(~ signature, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = PAL_GROUP, guide = "none") +
  labs(x = NULL, y = "Signature score (GSVA)") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6),
        strip.text = element_text(size = 6))
save_fig(p_sig, "Fig2D_signature_scores", width = 180, height = 60)

saveRDS(list(gsea = gsea_res, gsva = gsva_mat, signatures = score_mat),
        file.path(DIR_RES, "enrichment.rds"))
write_session_info("03_enrichment")

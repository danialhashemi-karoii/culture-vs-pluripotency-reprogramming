## 02_dge.R -------------------------------------------------------------------
## Differential expression with limma, and the main descriptive figure panel:
## volcano, PCA, sample correlation heatmap, top-DEG heatmap.
## Output: deg_table.csv, Figure 1.
## -----------------------------------------------------------------------------
source("R/00_setup.R")

suppressPackageStartupMessages({
  library(limma); library(Biobase); library(ggrepel); library(ComplexHeatmap)
  library(circlize)
})

eset   <- readRDS(file.path(DIR_RES, "eset_rma.rds"))
design <- pData(eset)
design$group <- factor(design$group, levels = c("MSC", "hiPSC"))

## ---- 1. fit the model ---------------------------------------------------------
mm <- model.matrix(~ 0 + group, data = design)
colnames(mm) <- levels(design$group)

## If each hiPSC line came from a named MSC donor, treat donor as a blocking
## factor. This is a paired design and it raises power substantially with small n.
if ("donor" %in% names(design) && dplyr::n_distinct(design$donor) > 1 &&
    all(table(design$donor, design$group) > 0)) {
  corfit <- duplicateCorrelation(exprs(eset), mm, block = design$donor)
  fit <- lmFit(eset, mm, block = design$donor,
               correlation = corfit$consensus.correlation)
  message("paired model, consensus correlation = ",
          round(corfit$consensus.correlation, 3))
} else {
  fit <- lmFit(eset, mm)
  message("unpaired model")
}

contr <- makeContrasts(hiPSC_vs_MSC = hiPSC - MSC, levels = mm)
fit2  <- eBayes(contrasts.fit(fit, contr), trend = TRUE, robust = TRUE)

deg <- topTable(fit2, coef = "hiPSC_vs_MSC", number = Inf, sort.by = "P") |>
  as_tibble(rownames = "gene") |>
  mutate(direction = case_when(
    adj.P.Val < P_ADJ_CUT & logFC >=  LFC_CUT ~ "Up",
    adj.P.Val < P_ADJ_CUT & logFC <= -LFC_CUT ~ "Down",
    TRUE ~ "NS"))

write_csv(deg, file.path(DIR_RES, "deg_table.csv"))
message(sprintf("DEGs at FDR<%.2f and |log2FC|>%g: %d up, %d down",
                P_ADJ_CUT, LFC_CUT,
                sum(deg$direction == "Up"), sum(deg$direction == "Down")))

## ---- 2A. volcano ---------------------------------------------------------------
## Label only genes the paper actually discusses; a volcano crowded with labels
## is unreadable at print size.
label_genes <- c("HMGA2", "IGF2BP1", "IGF2BP3", "VSNL1", "NNAT", "VANGL2",
                 "PHLDB2", "LIN28B", "CSF1", "CD68", "STAT1", "DCN", "B2M",
                 "PMP22", "HMOX1", "CRYAB")

p_volcano <- ggplot(deg, aes(logFC, -log10(adj.P.Val))) +
  geom_point(aes(colour = direction), size = 0.5, alpha = 0.7) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = 2,
             linewidth = 0.25, colour = "grey40") +
  geom_hline(yintercept = -log10(P_ADJ_CUT), linetype = 2,
             linewidth = 0.25, colour = "grey40") +
  geom_text_repel(
    data = dplyr::filter(deg, gene %in% label_genes, direction != "NS"),
    aes(label = gene), size = 1.9, segment.size = 0.2, min.segment.length = 0,
    max.overlaps = Inf, box.padding = 0.3) +
  scale_colour_manual(values = PAL_DIR, name = NULL,
                      breaks = c("Up", "Down")) +
  labs(x = expression(log[2] ~ "fold change (hiPSC / MSC)"),
       y = expression(-log[10] ~ "FDR")) +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1))

## ---- 2B. PCA -------------------------------------------------------------------
## Use the most variable genes, not all of them: that is the convention and it
## sharpens the separation without inflating it.
vg  <- head(order(matrixStats::rowVars(exprs(eset)), decreasing = TRUE), 2000)
pc  <- prcomp(t(exprs(eset)[vg, ]), scale. = FALSE)
pv  <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pc_df <- as.data.frame(pc$x[, 1:2]) |>
  rownames_to_column("sample") |>
  left_join(as_tibble(design, rownames = "sample"), by = "sample")

p_pca <- ggplot(pc_df, aes(PC1, PC2, colour = group)) +
  stat_ellipse(aes(fill = group), geom = "polygon", alpha = 0.12,
               colour = NA, type = "norm", level = 0.8) +
  geom_point(size = 2.2) +
  geom_text_repel(aes(label = sample), size = 1.8, segment.size = 0.2,
                  show.legend = FALSE) +
  scale_colour_manual(values = PAL_GROUP, name = NULL) +
  scale_fill_manual(values = PAL_GROUP, guide = "none") +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       subtitle = paste0("top 2,000 variable genes")) +
  theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0))

## ---- 2C. sample-sample correlation ---------------------------------------------
cm <- cor(exprs(eset)[vg, ], method = "spearman")
ha <- HeatmapAnnotation(
  Group = design$group,
  col = list(Group = PAL_GROUP),
  annotation_name_gp = grid::gpar(fontsize = 7),
  simple_anno_size = unit(2.5, "mm"),
  annotation_legend_param = list(title_gp = grid::gpar(fontsize = 7),
                                 labels_gp = grid::gpar(fontsize = 6)))

hm_cor <- Heatmap(
  cm, name = "Spearman rho",
  col = colorRamp2(c(min(cm), (min(cm) + 1) / 2, 1),
                   c("#2471A3", "#F7F7F7", "#C0392B")),
  top_annotation = ha,
  row_names_gp = grid::gpar(fontsize = 6),
  column_names_gp = grid::gpar(fontsize = 6),
  heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 7),
                              labels_gp = grid::gpar(fontsize = 6),
                              legend_height = unit(15, "mm")))

pdf(file.path(DIR_FIG, "Fig1C_sample_correlation.pdf"),
    width = 85 / 25.4, height = 75 / 25.4)
draw(hm_cor, merge_legend = TRUE)
dev.off()

## ---- 2D. top-DEG heatmap --------------------------------------------------------
top_n_genes <- 50
top_genes <- deg |>
  dplyr::filter(direction != "NS") |>
  dplyr::slice_max(abs(logFC), n = top_n_genes) |>
  dplyr::pull(gene)

z <- t(scale(t(exprs(eset)[top_genes, , drop = FALSE])))

hm_deg <- Heatmap(
  z, name = "Row z-score",
  col = colorRamp2(c(-2, 0, 2), c("#2471A3", "#F7F7F7", "#C0392B")),
  top_annotation = ha,
  column_split = design$group,
  row_names_gp = grid::gpar(fontsize = 5),
  column_names_gp = grid::gpar(fontsize = 6),
  show_column_dend = FALSE,
  row_title = NULL, column_title_gp = grid::gpar(fontsize = 7),
  heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 7),
                              labels_gp = grid::gpar(fontsize = 6),
                              legend_height = unit(15, "mm")))

pdf(file.path(DIR_FIG, "Fig1D_top_DEG_heatmap.pdf"),
    width = 85 / 25.4, height = 110 / 25.4)
draw(hm_deg, merge_legend = TRUE)
dev.off()

## ---- 3. assemble the ggplot half of Figure 1 --------------------------------------
fig1_top <- (p_volcano | p_pca) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 9, face = "bold"))
save_fig(fig1_top, "Fig1AB_volcano_PCA", width = 180, height = 80)

saveRDS(list(fit = fit2, deg = deg), file.path(DIR_RES, "limma_fit.rds"))
write_session_info("02_dge")

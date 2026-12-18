## 04_tf_activity.R ------------------------------------------------------------
## Transcription factor and pathway ACTIVITY inference. This replaces the STRING
## PPI figure as the mechanistic panel: STRING shows which proteins co-occur in
## the literature, decoupleR shows which regulators are active in YOUR data.
## Output: Figure 3.
## -----------------------------------------------------------------------------
source("R/00_setup.R")

suppressPackageStartupMessages({
  library(decoupleR); library(Biobase); library(ggrepel)
})

eset <- readRDS(file.path(DIR_RES, "eset_rma.rds"))
deg  <- read_csv(file.path(DIR_RES, "deg_table.csv"), show_col_types = FALSE)

stat_mat <- matrix(deg$t, ncol = 1, dimnames = list(deg$gene, "hiPSC_vs_MSC"))

## ---- 1. TF activity from the CollecTRI / DoRothEA regulons -------------------
net_tf <- decoupleR::get_collectri(organism = "human", split_complexes = FALSE)

tf_act <- decoupleR::run_ulm(mat = stat_mat, net = net_tf,
                             .source = "source", .target = "target",
                             .mor = "mor", minsize = 5) |>
  dplyr::filter(statistic == "ulm") |>
  dplyr::mutate(padj = p.adjust(p_value, "BH")) |>
  dplyr::arrange(dplyr::desc(abs(score)))

write_csv(tf_act, file.path(DIR_RES, "tf_activity.csv"))

top_tf <- tf_act |>
  dplyr::slice_max(abs(score), n = 25) |>
  dplyr::mutate(source = forcats::fct_reorder(source, score))

p_tf <- ggplot(top_tf, aes(score, source, fill = score > 0)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c(`TRUE` = PAL_DIR[["Up"]],
                               `FALSE` = PAL_DIR[["Down"]]), guide = "none") +
  labs(x = "TF activity (univariate linear model score)", y = NULL,
       subtitle = "positive = more active in hiPSC") +
  theme(axis.text.y = element_text(size = 6, face = "italic"))
save_fig(p_tf, "Fig3A_TF_activity", width = 90, height = 100)

## ---- 2. Pathway activity with PROGENy ------------------------------------------
net_pw <- decoupleR::get_progeny(organism = "human", top = 500)

pw_act <- decoupleR::run_mlm(mat = stat_mat, net = net_pw,
                             .source = "source", .target = "target",
                             .mor = "weight", minsize = 5) |>
  dplyr::filter(statistic == "mlm") |>
  dplyr::mutate(padj = p.adjust(p_value, "BH"),
                source = forcats::fct_reorder(source, score))

write_csv(pw_act, file.path(DIR_RES, "pathway_activity.csv"))

p_pw <- ggplot(pw_act, aes(score, source, fill = score > 0)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_text(aes(label = ifelse(padj < 0.05, "*", ""),
                hjust = ifelse(score > 0, -0.4, 1.4)), size = 2.5) +
  scale_fill_manual(values = c(`TRUE` = PAL_DIR[["Up"]],
                               `FALSE` = PAL_DIR[["Down"]]), guide = "none") +
  labs(x = "Pathway activity (PROGENy)", y = NULL,
       subtitle = "* FDR < 0.05") +
  theme(axis.text.y = element_text(size = 6))
save_fig(p_pw, "Fig3B_pathway_activity", width = 85, height = 85)

## ---- 3. per-sample TF activity, to show replicate agreement --------------------
tf_sample <- decoupleR::run_ulm(mat = exprs(eset), net = net_tf,
                                .source = "source", .target = "target",
                                .mor = "mor", minsize = 5) |>
  dplyr::filter(statistic == "ulm")

tf_keep <- head(levels(top_tf$source), 20)
tf_wide <- tf_sample |>
  dplyr::filter(source %in% tf_keep) |>
  tidyr::pivot_wider(id_cols = source, names_from = condition,
                     values_from = score) |>
  tibble::column_to_rownames("source") |>
  as.matrix()

suppressPackageStartupMessages({library(ComplexHeatmap); library(circlize)})
ha <- HeatmapAnnotation(Group = pData(eset)[colnames(tf_wide), "group"],
                        col = list(Group = PAL_GROUP),
                        simple_anno_size = unit(2.5, "mm"),
                        annotation_name_gp = grid::gpar(fontsize = 6))

pdf(file.path(DIR_FIG, "Fig3C_TF_activity_per_sample.pdf"),
    width = 95 / 25.4, height = 85 / 25.4)
draw(Heatmap(t(scale(t(tf_wide))), name = "TF activity (z)",
             col = colorRamp2(c(-2, 0, 2), c("#2471A3", "#F7F7F7", "#C0392B")),
             top_annotation = ha,
             column_split = pData(eset)[colnames(tf_wide), "group"],
             row_names_gp = grid::gpar(fontsize = 6, fontface = "italic"),
             column_names_gp = grid::gpar(fontsize = 6),
             show_column_dend = FALSE,
             heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 7),
                                         labels_gp = grid::gpar(fontsize = 6))),
     merge_legend = TRUE)
dev.off()

## ---- 4. TF activity against TF expression --------------------------------------
## A TF that is active but not itself differentially expressed is the interesting
## case, and this scatter is the cleanest way to show it.
tf_expr <- deg |> dplyr::select(gene, logFC) |> dplyr::rename(source = gene)
cmp <- dplyr::inner_join(tf_act, tf_expr, by = "source")

p_cmp <- ggplot(cmp, aes(logFC, score)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_point(aes(colour = padj < 0.05), size = 0.8) +
  geom_text_repel(data = dplyr::slice_max(cmp, abs(score), n = 15),
                  aes(label = source), size = 1.9, fontface = "italic",
                  segment.size = 0.2, max.overlaps = Inf) +
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey70"),
                      name = "Activity FDR < 0.05") +
  labs(x = expression("TF" ~ log[2] ~ "fold change"), y = "TF activity score")
save_fig(p_cmp, "Fig3D_activity_vs_expression", width = 90, height = 75)

write_session_info("04_tf_activity")

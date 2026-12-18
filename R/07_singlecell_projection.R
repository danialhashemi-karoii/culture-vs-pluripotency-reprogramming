## 07_singlecell_projection.R --------------------------------------------------
## Project the bulk signature onto a public single-cell reprogramming atlas.
##
## Why: this is the only legitimate way to make a claim about reprogramming
## STAGES and cell-to-cell heterogeneity without generating new single-cell data.
## It replaces the time-series clustering panel, which has no time course behind
## it in the current manuscript.
##
## Suggested datasets (verify each in GEO before downloading):
##   GSE150311  human fibroblast -> primed/naive iPSC intermediates (Liu 2020)
##   GSE242423  human OSKM time course, paired scRNA + scATAC
##   GSE182158  human MSC atlas, 4 tissues, >130k cells
## Output: Figure 6.
## -----------------------------------------------------------------------------
source("R/00_setup.R")

suppressPackageStartupMessages({
  library(Seurat); library(UCell); library(ggrepel); library(patchwork)
})

## ---- 0. input ------------------------------------------------------------------
## EDIT: path to a Seurat object built from the downloaded matrices.
SC_FILE <- file.path(PROJ, "data", "sc_reprogramming.rds")
if (!file.exists(SC_FILE))
  stop("build a Seurat object at ", SC_FILE, " first (see README section 5)")

sc <- readRDS(SC_FILE)
DefaultAssay(sc) <- "RNA"
if (!"pseudotime" %in% colnames(sc@meta.data))
  message("no pseudotime column - run Monocle3 (section 6 below) or use the ",
          "authors' published day/stage labels in meta.data")

## ---- 1. signature scoring ------------------------------------------------------
deg <- read_csv(file.path(DIR_RES, "deg_table.csv"), show_col_types = FALSE)

sig <- list(
  hiPSC_up   = deg |> dplyr::filter(direction == "Up") |>
    dplyr::slice_max(logFC, n = 100) |> dplyr::pull(gene),
  MSC_up     = deg |> dplyr::filter(direction == "Down") |>
    dplyr::slice_min(logFC, n = 100) |> dplyr::pull(gene),
  LASSO_sig  = if (file.exists(file.path(DIR_RES, "lasso_signature.csv")))
    read_csv(file.path(DIR_RES, "lasso_signature.csv"),
             show_col_types = FALSE)$gene else character()
)
sig <- sig[lengths(sig) > 2]

sc <- UCell::AddModuleScore_UCell(sc, features = sig, name = "")
score_cols <- names(sig)

## ---- 2. UMAP panels -------------------------------------------------------------
stage_col <- intersect(c("stage", "day", "timepoint", "cell_type", "seurat_clusters"),
                       colnames(sc@meta.data))[1]

p_umap_stage <- DimPlot(sc, group.by = stage_col, label = TRUE, label.size = 2,
                        raster = TRUE, pt.size = 0.3) +
  scale_colour_manual(values = rep(PAL_QUAL, length.out = 30)) +
  labs(title = NULL) + theme_pub() + theme(legend.position = "none")

p_umap_score <- FeaturePlot(sc, features = score_cols, raster = TRUE,
                            pt.size = 0.3, combine = FALSE) |>
  lapply(function(p) p + scale_colour_gradientn(colours = PAL_SEQ) +
           theme_pub() + theme(plot.title = element_text(size = 7))) |>
  patchwork::wrap_plots(nrow = 1)

save_fig(p_umap_stage, "Fig6A_umap_stage", width = 85, height = 75)
save_fig(p_umap_score, "Fig6B_umap_signature_scores",
         width = 60 * length(score_cols), height = 65)

## ---- 3. signature score along the trajectory --------------------------------------
pt_col <- intersect(c("pseudotime", "day", "stage"), colnames(sc@meta.data))[1]
if (!is.na(pt_col)) {
  df <- sc@meta.data |>
    tibble::as_tibble(rownames = "cell") |>
    dplyr::select(cell, dplyr::all_of(c(pt_col, score_cols))) |>
    tidyr::pivot_longer(dplyr::all_of(score_cols), names_to = "signature",
                        values_to = "score")

  if (is.numeric(df[[pt_col]])) {
    p_traj <- ggplot(df, aes(.data[[pt_col]], score, colour = signature)) +
      geom_point(size = 0.15, alpha = 0.15, show.legend = FALSE) +
      geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
                  linewidth = 0.6, se = TRUE) +
      scale_colour_manual(values = PAL_QUAL, name = NULL) +
      labs(x = "Pseudotime", y = "Signature score (UCell)")
  } else {
    p_traj <- ggplot(df, aes(factor(.data[[pt_col]]), score, fill = signature)) +
      geom_boxplot(width = 0.7, outlier.shape = NA, linewidth = 0.25) +
      scale_fill_manual(values = PAL_QUAL, name = NULL) +
      labs(x = NULL, y = "Signature score (UCell)") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }
  save_fig(p_traj, "Fig6C_signature_along_trajectory", width = 110, height = 65)
}

## ---- 4. the hub genes, one panel -------------------------------------------------
hub <- intersect(c("HMGA2", "IGF2BP1", "IGF2BP3", "LIN28B", "NNAT", "VSNL1"),
                 rownames(sc))
if (length(hub)) {
  p_hub <- FeaturePlot(sc, features = hub, raster = TRUE, pt.size = 0.3,
                       combine = FALSE) |>
    lapply(function(p) p + scale_colour_gradientn(colours = PAL_SEQ) +
             theme_pub() +
             theme(plot.title = element_text(size = 7, face = "bold.italic"),
                   legend.position = "none")) |>
    patchwork::wrap_plots(nrow = 2)
  save_fig(p_hub, "Fig6D_hub_gene_expression", width = 150, height = 100)
}

## ---- 5. heterogeneity: how many cells reach the pluripotent state ----------------
## This is the quantitative claim microarray cannot make and single cell can.
if (!is.na(stage_col)) {
  thr <- quantile(sc$hiPSC_up, 0.9)
  frac <- sc@meta.data |>
    tibble::as_tibble() |>
    dplyr::group_by(stage = .data[[stage_col]]) |>
    dplyr::summarise(n = dplyr::n(),
                     frac = mean(hiPSC_up > thr), .groups = "drop")

  p_frac <- ggplot(frac, aes(stage, frac)) +
    geom_col(fill = PAL_GROUP[["hiPSC"]], width = 0.7) +
    geom_text(aes(label = scales::percent(frac, accuracy = 0.1)),
              vjust = -0.4, size = 1.9) +
    scale_y_continuous(labels = scales::percent_format(),
                       expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "Cells above the 90th-percentile hiPSC score") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_fig(p_frac, "Fig6E_fraction_reaching_pluripotency", width = 90, height = 65)
  write_csv(frac, file.path(DIR_RES, "sc_fraction_by_stage.csv"))
}

saveRDS(sc@meta.data, file.path(DIR_RES, "sc_metadata_scored.rds"))
write_session_info("07_singlecell")

## ---- 6. notes on building the Seurat object --------------------------------------
## Trajectory, if the authors did not publish one:
##   library(monocle3)
##   cds <- new_cell_data_set(GetAssayData(sc, layer = "counts"),
##                            cell_metadata = sc@meta.data,
##                            gene_metadata = data.frame(
##                              gene_short_name = rownames(sc),
##                              row.names = rownames(sc)))
##   cds <- preprocess_cds(cds) |> reduce_dimension() |> cluster_cells() |>
##          learn_graph()
##   cds <- order_cells(cds, root_cells = <the day-0 cells>)
##   sc$pseudotime <- pseudotime(cds)[colnames(sc)]
##
## Deconvolution of the bulk arrays using the same reference:
##   library(BayesPrism)
##   prism <- new.prism(reference = sc_counts, mixture = t(2^exprs(eset)),
##                      cell.type.labels = sc$cell_type, input.type = "count.matrix")
##   res <- run.prism(prism)
##   theta <- get.fraction(res, which.theta = "final", state.or.type = "type")
## Report theta for the hiPSC samples: it is the direct answer to "is there
## residual MSC contamination in your lines?".

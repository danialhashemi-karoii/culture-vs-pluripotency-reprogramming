## 01_qc_normalise.R ----------------------------------------------------------
## Read raw CEL files, run array QC, normalise with RMA, test for batch effects.
## Output: eset_rma.rds, QC figures (Supplementary Figure S1).
## -----------------------------------------------------------------------------
source("R/00_setup.R")

suppressPackageStartupMessages({
  library(oligo); library(limma); library(sva); library(Biobase)
})

## ---- 1. read design and CEL files -------------------------------------------
stopifnot(file.exists(DESIGN_FILE))
design <- read_csv(DESIGN_FILE, show_col_types = FALSE)
stopifnot(all(c("file", "sample", "group") %in% names(design)))
design$group <- factor(design$group, levels = c("MSC", "hiPSC"))

cel_paths <- file.path(DIR_CEL, design$file)
if (!all(file.exists(cel_paths)))
  stop("missing CEL files: ", paste(design$file[!file.exists(cel_paths)], collapse = ", "))

raw <- read.celfiles(cel_paths, sampleNames = design$sample)
pData(raw) <- as.data.frame(design, row.names = design$sample)

message("read ", ncol(raw), " arrays: ", paste(table(design$group), collapse = " / "))

## ---- 2. QC on raw data -------------------------------------------------------
## arrayQualityMetrics writes a full HTML report; keep it as a supplementary file.
arrayQualityMetrics::arrayQualityMetrics(
  expressionset = raw,
  outdir        = file.path(DIR_RES, "QC_raw"),
  force         = TRUE,
  do.logtransform = TRUE,
  intgroup      = "group")

## Probe-level model metrics: RLE and NUSE are the standard Affymetrix QC pair.
## An array with median RLE far from 0, or median NUSE above ~1.05, is suspect.
plm <- oligo::fitProbeLevelModel(raw)

qc_long <- function(mat, metric) {
  as.data.frame(mat) |>
    pivot_longer(everything(), names_to = "sample", values_to = "value") |>
    mutate(metric = metric)
}
rle_mat  <- oligo::RLE(plm,  type = "values")
nuse_mat <- oligo::NUSE(plm, type = "values")

qc_df <- bind_rows(qc_long(rle_mat, "RLE"), qc_long(nuse_mat, "NUSE")) |>
  left_join(design[, c("sample", "group")], by = "sample")

p_qc <- ggplot(qc_df, aes(x = sample, y = value, fill = group)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.25) +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = PAL_GROUP, name = NULL) +
  labs(x = NULL, y = NULL,
       subtitle = "RLE centred on 0 and NUSE near 1 indicate usable arrays") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_qc, "FigS1_probe_level_QC", width = 120, height = 100)

## ---- 3. normalise -------------------------------------------------------------
## RMA = background correction + quantile normalisation + median polish summary.
## For Clariom S, summarise at the transcript ("core") level.
eset <- oligo::rma(raw)

## Intensity distribution before and after normalisation.
dist_df <- bind_rows(
  as.data.frame(log2(exprs(raw)[sample(nrow(raw), 2e4), ])) |>
    pivot_longer(everything(), names_to = "sample", values_to = "value") |>
    mutate(stage = "Raw (log2)"),
  as.data.frame(exprs(eset)) |>
    pivot_longer(everything(), names_to = "sample", values_to = "value") |>
    mutate(stage = "RMA normalised")
) |> left_join(design[, c("sample", "group")], by = "sample")

p_dist <- ggplot(dist_df, aes(x = value, colour = group, group = sample)) +
  geom_density(linewidth = 0.4) +
  facet_wrap(~ stage, scales = "free") +
  scale_colour_manual(values = PAL_GROUP, name = NULL) +
  labs(x = expression(log[2] ~ "intensity"), y = "Density")
save_fig(p_dist, "FigS1b_intensity_distributions", width = 140, height = 60)

## ---- 4. annotate --------------------------------------------------------------
suppressPackageStartupMessages(library(clariomshumantranscriptcluster.db))
ann <- AnnotationDbi::select(
  clariomshumantranscriptcluster.db,
  keys    = featureNames(eset),
  columns = c("SYMBOL", "ENTREZID", "GENENAME"),
  keytype = "PROBEID") |>
  dplyr::filter(!is.na(SYMBOL)) |>
  dplyr::distinct(PROBEID, .keep_all = TRUE)

## Drop unannotated probes and collapse duplicate symbols by highest mean signal.
eset <- eset[featureNames(eset) %in% ann$PROBEID, ]
fData(eset) <- ann[match(featureNames(eset), ann$PROBEID), ]

keep <- order(rowMeans(exprs(eset)), decreasing = TRUE)
eset <- eset[keep, ]
eset <- eset[!duplicated(fData(eset)$SYMBOL), ]
featureNames(eset) <- fData(eset)$SYMBOL
message("after annotation and collapsing: ", nrow(eset), " genes")

## ---- 5. batch check -----------------------------------------------------------
## The reviewer's question is always: is the MSC/hiPSC split driven by batch?
## Answer it with a PCA coloured by batch, not only by group.
pc <- prcomp(t(exprs(eset)), scale. = FALSE)
pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pc_df <- as.data.frame(pc$x[, 1:3]) |>
  rownames_to_column("sample") |>
  left_join(design, by = "sample")

p_batch <- ggplot(pc_df, aes(PC1, PC2)) +
  geom_point(aes(colour = group,
                 shape = if ("batch" %in% names(pc_df)) factor(batch) else NULL),
             size = 2.2) +
  scale_colour_manual(values = PAL_GROUP, name = NULL) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       shape = "Batch")
save_fig(p_batch, "FigS1c_PCA_by_batch", width = 90, height = 70)

## If batch is confounded with group you cannot remove it; say so in the paper.
if ("batch" %in% names(design) && dplyr::n_distinct(design$batch) > 1) {
  tab <- table(design$batch, design$group)
  print(tab)
  if (any(rowSums(tab > 0) == 1) && any(colSums(tab > 0) == 1))
    warning("batch is confounded with group - ComBat cannot fix this; report it")
  else {
    mod  <- model.matrix(~ group, data = pData(eset))
    exprs(eset) <- sva::ComBat(dat = exprs(eset), batch = design$batch, mod = mod)
    message("ComBat applied")
  }
}

saveRDS(eset,   file.path(DIR_RES, "eset_rma.rds"))
write_csv(pc_df, file.path(DIR_RES, "pca_coordinates.csv"))
write_session_info("01_qc")

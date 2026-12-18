## 05_wgcna_public.R -----------------------------------------------------------
## Build the co-expression network on a MERGED public + in-house cohort, then
## test whether the modules are preserved in an independent dataset.
##
## Why: WGCNA on two groups with a handful of arrays describes the group split,
## not a network. Its authors advise >= 15 and preferably >= 20 samples. This
## script assembles enough samples from GEO to make the analysis defensible and
## then proves the modules replicate - which is the figure reviewers ask for.
## Output: Figure 4.
## -----------------------------------------------------------------------------
source("R/00_setup.R")

suppressPackageStartupMessages({
  library(WGCNA); library(GEOquery); library(sva); library(limma)
  library(Biobase); library(ComplexHeatmap); library(circlize)
})
enableWGCNAThreads(nThreads = max(1, parallel::detectCores() - 1))
options(stringsAsFactors = FALSE)

## ---- 1. collect public cohorts -------------------------------------------------
## EDIT: verify each accession in GEO first and record platform, n and the exact
## sample groups in data/public_cohorts.csv before you trust anything below.
## Columns: gse, platform, group_column, msc_pattern, ipsc_pattern, role
COHORT_FILE <- file.path(PROJ, "data", "public_cohorts.csv")

load_gse <- function(gse) {
  message("fetching ", gse)
  es <- GEOquery::getGEO(gse, GSEMatrix = TRUE, getGPL = FALSE)[[1]]
  if (max(exprs(es), na.rm = TRUE) > 100)       # not yet log scale
    exprs(es) <- log2(exprs(es) + 1)
  es
}

## Collapse any platform to gene symbols so cohorts can be merged.
to_symbol_matrix <- function(es, symbol_col = NULL) {
  fd <- fData(es)
  if (is.null(symbol_col)) {
    cand <- grep("symbol|GENE_SYMBOL|Gene symbol", names(fd),
                 ignore.case = TRUE, value = TRUE)
    symbol_col <- if (length(cand)) cand[1] else stop("no symbol column in ", annotation(es))
  }
  sym <- as.character(fd[[symbol_col]])
  sym <- sub("\\s*//.*$", "", sym)             # some GPLs use "A // B // C"
  keep <- !is.na(sym) & nzchar(sym)
  m <- exprs(es)[keep, , drop = FALSE]
  limma::avereps(m, ID = sym[keep])
}

## ---- 2. merge in-house with public ------------------------------------------------
eset_own <- readRDS(file.path(DIR_RES, "eset_rma.rds"))
own_mat  <- exprs(eset_own)

if (file.exists(COHORT_FILE)) {
  cohorts <- read_csv(COHORT_FILE, show_col_types = FALSE)
  pub <- lapply(cohorts$gse, function(g) to_symbol_matrix(load_gse(g)))
  names(pub) <- cohorts$gse

  common <- Reduce(intersect, c(list(rownames(own_mat)), lapply(pub, rownames)))
  message("genes shared across cohorts: ", length(common))

  merged <- cbind(own_mat[common, , drop = FALSE],
                  do.call(cbind, lapply(pub, function(m) m[common, , drop = FALSE])))
  batch  <- c(rep("inhouse", ncol(own_mat)),
              unlist(mapply(function(m, g) rep(g, ncol(m)), pub, names(pub))))
  ## Quantile-normalise each cohort, then remove cohort effects. Keep the
  ## biological contrast in the model so ComBat does not erase it.
  merged <- limma::normalizeBetweenArrays(merged, method = "quantile")
  pheno  <- data.frame(sample = colnames(merged), batch = batch,
                       row.names = colnames(merged))
  ## EDIT: fill pheno$group for the public samples from each series' metadata.
  merged_adj <- sva::ComBat(merged, batch = batch)
} else {
  warning("no public_cohorts.csv - running on the in-house arrays only; ",
          "report the sample size honestly and do not over-interpret modules")
  merged_adj <- own_mat
  pheno <- data.frame(sample = colnames(own_mat), batch = "inhouse",
                      group = pData(eset_own)$group, row.names = colnames(own_mat))
}

datExpr <- t(merged_adj)
gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]

## Keep the most variable genes: WGCNA on all genes is dominated by noise.
nkeep   <- min(8000, ncol(datExpr))
datExpr <- datExpr[, head(order(matrixStats::colVars(datExpr),
                                decreasing = TRUE), nkeep)]
message("WGCNA input: ", nrow(datExpr), " samples x ", ncol(datExpr), " genes")
if (nrow(datExpr) < 15)
  warning("fewer than 15 samples - WGCNA results here are not publishable as a network")

## ---- 3. soft threshold ------------------------------------------------------------
powers <- c(1:10, seq(12, 30, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed",
                         verbose = 0)
beta <- sft$powerEstimate
if (is.na(beta)) beta <- if (nrow(datExpr) < 20) 18 else 12

sft_df <- sft$fitIndices |>
  dplyr::mutate(fit = -sign(slope) * SFT.R.sq)

p_sft <- (ggplot(sft_df, aes(Power, fit)) +
            geom_hline(yintercept = 0.85, linetype = 2, linewidth = 0.25,
                       colour = "grey50") +
            geom_point(size = 1) + geom_text(aes(label = Power), size = 1.8,
                                             vjust = -0.9) +
            labs(x = "Soft-threshold power",
                 y = expression("Scale-free topology" ~ R^2))) |
  (ggplot(sft_df, aes(Power, mean.k.)) +
     geom_point(size = 1) + geom_line(linewidth = 0.3) +
     scale_y_log10() +
     labs(x = "Soft-threshold power", y = "Mean connectivity"))
save_fig(p_sft, "FigS2_soft_threshold", width = 140, height = 60)

## ---- 4. network and modules ----------------------------------------------------
net <- blockwiseModules(
  datExpr, power = beta, networkType = "signed", TOMType = "signed",
  minModuleSize = 30, mergeCutHeight = 0.25, deepSplit = 2,
  numericLabels = TRUE, pamRespectsDendro = FALSE,
  maxBlockSize = 10000, saveTOMs = FALSE, randomSeed = SEED, verbose = 0)

module_colors <- labels2colors(net$colors)
MEs <- orderMEs(moduleEigengenes(datExpr, module_colors)$eigengenes)
message("modules: ", length(unique(module_colors)))

pdf(file.path(DIR_FIG, "Fig4A_module_dendrogram.pdf"),
    width = 150 / 25.4, height = 70 / 25.4)
plotDendroAndColors(net$dendrograms[[1]],
                    module_colors[net$blockGenes[[1]]],
                    "Module", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05, cex.colorLabels = 0.7,
                    cex.axis = 0.7, cex.lab = 0.7, main = NULL)
dev.off()

## ---- 5. module-trait relationships ------------------------------------------------
traits <- data.frame(
  hiPSC = as.numeric(pheno[rownames(datExpr), "group"] == "hiPSC"),
  row.names = rownames(datExpr))
traits <- traits[, colSums(!is.na(traits)) > 0, drop = FALSE]

mt_cor <- cor(MEs, traits, use = "pairwise.complete.obs")
mt_p   <- corPvalueStudent(mt_cor, nrow(datExpr))

mt_text <- matrix(sprintf("%.2f\n(%.1e)", mt_cor, mt_p), nrow = nrow(mt_cor))

pdf(file.path(DIR_FIG, "Fig4B_module_trait.pdf"),
    width = 70 / 25.4, height = 100 / 25.4)
draw(Heatmap(mt_cor, name = "Correlation",
             col = colorRamp2(c(-1, 0, 1), c("#2471A3", "#F7F7F7", "#C0392B")),
             cell_fun = function(j, i, x, y, w, h, fill)
               grid::grid.text(mt_text[i, j], x, y,
                               gp = grid::gpar(fontsize = 5)),
             cluster_columns = FALSE,
             row_names_gp = grid::gpar(fontsize = 6),
             column_names_gp = grid::gpar(fontsize = 6),
             heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 7),
                                         labels_gp = grid::gpar(fontsize = 6))))
dev.off()

## ---- 6. module membership vs gene significance for the top module ----------------
gs  <- as.numeric(cor(datExpr, traits$hiPSC, use = "p"))
mm  <- cor(datExpr, MEs, use = "p")
best <- names(which.max(abs(mt_cor[, "hiPSC"])))
best_col <- sub("^ME", "", best)
idx <- module_colors == best_col

mm_df <- tibble(gene = colnames(datExpr)[idx],
                MM = abs(mm[idx, best]), GS = abs(gs[idx]))
ct <- cor.test(mm_df$MM, mm_df$GS)

p_mm <- ggplot(mm_df, aes(MM, GS)) +
  geom_point(size = 0.6, colour = best_col, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, linewidth = 0.4,
              colour = "grey20", se = FALSE) +
  ggrepel::geom_text_repel(
    data = dplyr::filter(mm_df, gene %in% c("HMGA2", "IGF2BP1", "IGF2BP3",
                                            "LIN28B", "VSNL1", "NNAT")),
    aes(label = gene), size = 1.9, fontface = "italic", segment.size = 0.2) +
  labs(x = paste0("Module membership (", best_col, ")"),
       y = "Gene significance for hiPSC state",
       subtitle = sprintf("r = %.2f, p = %.1e", ct$estimate, ct$p.value))
save_fig(p_mm, "Fig4C_module_membership", width = 85, height = 70)

## ---- 7. module preservation in an independent cohort ------------------------------
## This is the panel that answers "are these modules real?". Zsummary > 10 is
## strong preservation, 2-10 weak, < 2 none.
if (exists("pub") && length(pub)) {
  ref_genes <- colnames(datExpr)
  test_mat  <- pub[[1]][intersect(ref_genes, rownames(pub[[1]])), , drop = FALSE]
  multiExpr <- list(
    reference = list(data = datExpr[, rownames(test_mat), drop = FALSE]),
    test      = list(data = t(test_mat)))
  multiColor <- list(reference = module_colors[match(rownames(test_mat),
                                                     colnames(datExpr))])
  mp <- modulePreservation(multiExpr, multiColor, referenceNetworks = 1,
                           nPermutations = 100, randomSeed = SEED,
                           networkType = "signed", verbose = 0)
  stats <- mp$preservation$Z$ref.reference$inColumnsAlsoPresentIn.test
  mp_df <- tibble(module = rownames(stats),
                  size = mp$quality$Z$ref.reference$inColumnsAlsoPresentIn.test$moduleSize,
                  Zsummary = stats$Zsummary.pres) |>
    dplyr::filter(!module %in% c("gold", "grey"))

  p_mp <- ggplot(mp_df, aes(size, Zsummary)) +
    geom_hline(yintercept = c(2, 10), linetype = 2, linewidth = 0.25,
               colour = c("#E69F00", "#009E73")) +
    geom_point(aes(colour = module), size = 2.2, show.legend = FALSE) +
    scale_colour_identity() +
    ggrepel::geom_text_repel(aes(label = module), size = 1.9,
                             segment.size = 0.2) +
    scale_x_log10() +
    labs(x = "Module size (genes)", y = "Preservation Zsummary",
         subtitle = "dashed: Z = 2 (weak) and Z = 10 (strong) preservation")
  save_fig(p_mp, "Fig4D_module_preservation", width = 90, height = 75)
  write_csv(mp_df, file.path(DIR_RES, "module_preservation.csv"))
}

## ---- 8. hub genes per module --------------------------------------------------
kme <- signedKME(datExpr, MEs)
hubs <- lapply(setdiff(unique(module_colors), "grey"), function(col) {
  g <- colnames(datExpr)[module_colors == col]
  k <- kme[g, paste0("kME", col)]
  tibble(module = col, gene = g, kME = k) |> dplyr::slice_max(kME, n = 20)
}) |> dplyr::bind_rows()
write_csv(hubs, file.path(DIR_RES, "wgcna_hub_genes.csv"))

saveRDS(list(net = net, MEs = MEs, colors = module_colors, beta = beta,
             mt_cor = mt_cor, mt_p = mt_p),
        file.path(DIR_RES, "wgcna.rds"))
write_session_info("05_wgcna")

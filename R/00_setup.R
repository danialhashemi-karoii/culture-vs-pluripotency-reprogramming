## 00_setup.R -----------------------------------------------------------------
## Shared configuration, package installation and a publication figure theme.
## Source this first; every other script starts by sourcing it.
## Project: MSC -> hiPSC microarray (Affymetrix Clariom S Human)
## -----------------------------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

## ---- paths ------------------------------------------------------------------
## Run every script from the analysis/ directory: setwd("path/to/analysis").
PROJ <- getwd()
if (!dir.exists(file.path(PROJ, "R")))
  stop("run these scripts from the analysis/ directory (it must contain R/)")

DIR_CEL   <- file.path(PROJ, "data", "CEL")      # put the raw .CEL files here
DIR_RES   <- file.path(PROJ, "results")
DIR_FIG   <- file.path(PROJ, "figures")
for (d in c(DIR_RES, DIR_FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

## ---- experimental design ------------------------------------------------------
## EDIT THIS. One row per CEL file, in the same order as list.files(DIR_CEL).
## `group` must be a factor with the reference level first.
## `donor`/`clone` let us fit a paired model, which is the right model when the
## hiPSC lines were derived from the same MSC donors.
DESIGN_FILE <- file.path(PROJ, "data", "design.csv")
## Expected columns: file, sample, group (MSC|hiPSC), donor, clone, batch

## ---- analysis parameters ------------------------------------------------------
P_ADJ_CUT  <- 0.05
LFC_CUT    <- 1
SPECIES    <- "Homo sapiens"
ORG_DB     <- "org.Hs.eg.db"
SEED       <- 20261217
set.seed(SEED)

## ---- packages -----------------------------------------------------------------
cran_pkgs <- c("ggplot2", "ggrepel", "dplyr", "tidyr", "tibble", "readr",
               "stringr", "patchwork", "pheatmap", "RColorBrewer", "scales",
               "glmnet", "caret", "randomForest", "pROC", "forcats", "cowplot",
               "ggpubr", "circlize", "WGCNA", "matrixStats", "data.table",
               "mgcv", "Seurat", "UCell")

bioc_pkgs <- c("oligo", "limma", "sva", "arrayQualityMetrics", "affycoretools",
               "pd.clariom.s.human", "clariomshumantranscriptcluster.db",
               "org.Hs.eg.db", "clusterProfiler", "enrichplot", "fgsea",
               "GSVA", "msigdbr", "ComplexHeatmap", "decoupleR", "GEOquery",
               "AnnotationDbi", "Biobase")

install_if_missing <- function(cran = character(), bioc = character()) {
  if (length(cran)) {
    miss <- setdiff(cran, rownames(installed.packages()))
    if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
  }
  if (length(bioc)) {
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager", repos = "https://cloud.r-project.org")
    miss <- setdiff(bioc, rownames(installed.packages()))
    if (length(miss)) BiocManager::install(miss, ask = FALSE, update = FALSE)
  }
  invisible(TRUE)
}

## Run once:
##   source("R/00_setup.R"); install_if_missing(cran_pkgs, bioc_pkgs)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble)
  library(readr);   library(stringr); library(patchwork)
  library(forcats); library(matrixStats)
})

## ---- figure style ---------------------------------------------------------------
## One palette for the whole paper. Colour-blind safe (Okabe-Ito derived).
PAL_GROUP <- c(MSC = "#0072B2", hiPSC = "#D55E00")
PAL_DIR   <- c(Up = "#C0392B", Down = "#2471A3", NS = "#BDC3C7")
PAL_SEQ   <- colorRampPalette(c("#2471A3", "#F7F7F7", "#C0392B"))(101)
PAL_QUAL  <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#56B4E9",
               "#E69F00", "#8E44AD", "#117A65", "#7F8C8D")

theme_pub <- function(base_size = 8, base_family = "") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_line(linewidth = 0.25, colour = "grey92"),
      panel.border       = element_rect(linewidth = 0.4, colour = "grey20"),
      axis.text          = element_text(colour = "grey20", size = base_size - 0.5),
      axis.title         = element_text(colour = "black", size = base_size),
      axis.ticks         = element_line(linewidth = 0.3, colour = "grey20"),
      legend.key.size    = unit(3, "mm"),
      legend.background  = element_blank(),
      legend.title       = element_text(size = base_size - 0.5),
      legend.text        = element_text(size = base_size - 1),
      strip.background   = element_rect(fill = "grey95", colour = "grey20",
                                        linewidth = 0.4),
      strip.text         = element_text(size = base_size - 0.5, colour = "black"),
      plot.title         = element_text(size = base_size + 1, face = "bold",
                                        hjust = 0),
      plot.subtitle      = element_text(size = base_size - 0.5, colour = "grey30"),
      plot.tag           = element_text(size = base_size + 3, face = "bold")
    )
}
theme_set(theme_pub())

## Journals want 300 dpi minimum for photographs and 600+ dpi for line art.
## Width in mm: 85 = single column, 180 = double column (Nature/Cell style).
save_fig <- function(plot, name, width = 85, height = 70, dpi = 600,
                     formats = c("pdf", "tiff", "png")) {
  for (fmt in formats) {
    f <- file.path(DIR_FIG, paste0(name, ".", fmt))
    args <- list(filename = f, plot = plot, width = width, height = height,
                 units = "mm", dpi = dpi)
    if (fmt == "tiff") args$compression <- "lzw"
    do.call(ggsave, args)
  }
  message("wrote ", name, " (", paste(formats, collapse = ", "), ")")
  invisible(plot)
}

## Always record the software state: reviewers at high-IF journals ask for it.
write_session_info <- function(tag = "session") {
  f <- file.path(DIR_RES, paste0(tag, "_sessionInfo.txt"))
  writeLines(capture.output(sessionInfo()), f)
  invisible(f)
}

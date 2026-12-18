## install.R -------------------------------------------------------------------
## Install everything the pipeline needs. Run once, from the analysis/ directory:
##   Rscript install.R
## Expect 20-60 minutes the first time. Safe to re-run; it skips what is present.
## -----------------------------------------------------------------------------

options(repos = c(CRAN = "https://cloud.r-project.org"),
        timeout = 3600,
        Ncpus = max(1, parallel::detectCores() - 1))

cran_pkgs <- c(
  "BiocManager", "jsonlite", "purrr",
  "ggplot2", "ggrepel", "dplyr", "tidyr", "tibble", "readr", "stringr",
  "forcats", "patchwork", "pheatmap", "RColorBrewer", "scales", "cowplot",
  "ggpubr", "circlize", "matrixStats", "data.table", "mgcv",
  "glmnet", "caret", "randomForest", "pROC",
  "WGCNA", "Seurat", "UCell"
)

bioc_pkgs <- c(
  "oligo", "limma", "sva", "arrayQualityMetrics", "Biobase", "AnnotationDbi",
  "pd.clariom.s.human", "clariomshumantranscriptcluster.db", "org.Hs.eg.db",
  "clusterProfiler", "enrichplot", "fgsea", "GSVA", "msigdbr",
  "ComplexHeatmap", "decoupleR", "GEOquery"
)

installed <- rownames(installed.packages())

need_cran <- setdiff(cran_pkgs, installed)
if (length(need_cran)) {
  message("installing from CRAN: ", paste(need_cran, collapse = ", "))
  install.packages(need_cran)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
installed <- rownames(installed.packages())
need_bioc <- setdiff(bioc_pkgs, installed)
if (length(need_bioc)) {
  message("installing from Bioconductor: ", paste(need_bioc, collapse = ", "))
  BiocManager::install(need_bioc, ask = FALSE, update = FALSE)
}

## UCell is on Bioconductor in recent releases and on GitHub otherwise.
if (!requireNamespace("UCell", quietly = TRUE)) {
  try(BiocManager::install("UCell", ask = FALSE, update = FALSE), silent = TRUE)
}

## ---- report ------------------------------------------------------------------
installed <- rownames(installed.packages())
missing   <- setdiff(c(cran_pkgs, bioc_pkgs), installed)

cat("\n", strrep("-", 60), "\n", sep = "")
if (length(missing)) {
  cat("STILL MISSING (", length(missing), "):\n", sep = "")
  cat(paste0("  - ", missing, collapse = "\n"), "\n")
  cat("\nMost failures are system libraries. On Ubuntu/Debian:\n")
  cat("  sudo apt-get install -y libcurl4-openssl-dev libssl-dev libxml2-dev \\\n")
  cat("       libfontconfig1-dev libharfbuzz-dev libfribidi-dev \\\n")
  cat("       libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \\\n")
  cat("       libglpk-dev libhdf5-dev cmake\n")
  cat("Then run this script again.\n")
} else {
  cat("all packages installed\n")
}
cat(strrep("-", 60), "\n", sep = "")
cat("R version: ", R.version.string, "\n", sep = "")

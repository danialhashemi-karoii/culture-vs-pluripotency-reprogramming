## 09_build_public_cohort.R ---------------------------------------------------
## Search GEO, download candidate series, harmonise them to gene symbols and
## save one public cohort matrix. Run this BEFORE scripts 05 and 06.
##
## Design note, and it matters:
## Do NOT melt your Affymetrix arrays and public RNA-seq into one matrix and run
## WGCNA on the blob. Even after ComBat the platform effect dominates. Instead:
##   - build the network on the public RNA-seq cohort, where n is large enough;
##   - use YOUR arrays as the independent test set for modulePreservation;
##   - keep your arrays as the discovery set for differential expression.
## That is both cleaner statistically and a stronger story for a reviewer.
## -----------------------------------------------------------------------------
source("R/00_setup.R")

suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(sva); library(Biobase)
})

DIR_DATA <- file.path(PROJ, "data")
DIR_GEO  <- file.path(DIR_DATA, "geo_cache")
dir.create(DIR_GEO, showWarnings = FALSE, recursive = TRUE)
options(timeout = 3600)   # GEO supplementary files are slow

## ---- 1. search GEO -------------------------------------------------------------
## Run this to refresh the candidate list. It only queries metadata, so it is fast.
search_geo <- function(term, retmax = 100) {
  base <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
  url  <- paste0(base, "esearch.fcgi?db=gds&retmode=json&retmax=", retmax,
                 "&term=", utils::URLencode(term, reserved = TRUE))
  ids  <- jsonlite::fromJSON(url)$esearchresult$idlist
  if (!length(ids)) return(tibble())
  sm <- jsonlite::fromJSON(paste0(base, "esummary.fcgi?db=gds&retmode=json&id=",
                                  paste(ids, collapse = ",")))$result
  purrr::map_dfr(ids, function(i) {
    d <- sm[[i]]
    tibble(accession = d$accession %||% NA_character_,
           n_samples = d$n_samples %||% NA_integer_,
           taxon     = d$taxon     %||% NA_character_,
           type      = d$gdsType   %||% NA_character_,
           title     = d$title     %||% NA_character_)
  })
}

QUERIES <- c(
  bulk_reprogramming =
    'reprogramming AND pluripotency AND "Homo sapiens"[Organism] AND gse[Entry Type] AND 12:300[Number of Samples]',
  msc_vs_ipsc =
    '(("mesenchymal stem cell"[Title] OR "mesenchymal stromal"[Title]) AND (iPSC[Title] OR "induced pluripotent"[Title])) AND "Homo sapiens"[Organism] AND gse[Entry Type]',
  clariom_platform =
    '"Clariom S Human"[Title] OR GPL23159[Accession]'
)

if (interactive() || !file.exists(file.path(DIR_DATA, "geo_candidates.csv"))) {
  cand <- purrr::imap_dfr(QUERIES, function(q, nm) {
    Sys.sleep(1)
    dplyr::mutate(search_geo(q), query = nm)
  })
  write_csv(cand, file.path(DIR_DATA, "geo_candidates.csv"))
  message("wrote ", nrow(cand), " candidates to data/geo_candidates.csv")
}

## ---- 2. choose the series ------------------------------------------------------
## EDIT data/public_cohorts.csv. Open each accession in GEO first and confirm the
## platform, the sample count and which samples are somatic and which are
## pluripotent. A wrong group label here poisons everything downstream.
##
## Columns: gse, role, somatic_regex, pluripotent_regex, meta_field
##   role            : "network" (for WGCNA) or "validation" (for the ML test set)
##   somatic_regex   : regex matching somatic/MSC samples in meta_field
##   pluripotent_regex : regex matching iPSC/ESC samples
##   meta_field      : which pData column to match on, usually "title"
COHORT_FILE <- file.path(DIR_DATA, "public_cohorts.csv")
if (!file.exists(COHORT_FILE) ||
    nrow(read_csv(COHORT_FILE, show_col_types = FALSE)) == 0) {
  stop("fill in data/public_cohorts.csv first - see data/geo_candidates.csv ",
       "and data/geo_shortlist.csv for starting points")
}
cohorts <- read_csv(COHORT_FILE, show_col_types = FALSE)

## ---- 3. download and harmonise ---------------------------------------------------
symbol_column <- function(fd) {
  cand <- grep("^(gene[_. ]?symbol|symbol|GENE_SYMBOL)$", names(fd),
               ignore.case = TRUE, value = TRUE)
  if (!length(cand))
    cand <- grep("symbol", names(fd), ignore.case = TRUE, value = TRUE)
  if (!length(cand)) NA_character_ else cand[1]
}

fetch_one <- function(row) {
  message("--- ", row$gse)
  es <- GEOquery::getGEO(row$gse, GSEMatrix = TRUE, getGPL = TRUE,
                         destdir = DIR_GEO)[[1]]

  m <- Biobase::exprs(es)
  if (!nrow(m) || all(is.na(m)))
    stop(row$gse, " has no expression matrix in the series file; download the ",
         "supplementary counts yourself and add them manually")

  ## put everything on a log2 scale
  if (max(m, na.rm = TRUE) > 100) m <- log2(m + 1)

  ## collapse to gene symbols
  fd  <- Biobase::fData(es)
  col <- symbol_column(fd)
  if (is.na(col))
    stop(row$gse, ": no gene symbol column on platform ", Biobase::annotation(es))
  sym <- sub("\\s*//.*$", "", as.character(fd[[col]]))
  sym <- trimws(sub("\\s*///.*$", "", sym))
  keep <- !is.na(sym) & nzchar(sym) & sym != "---"
  m <- limma::avereps(m[keep, , drop = FALSE], ID = sym[keep])

  ## label the samples
  field <- row$meta_field %||% "title"
  txt   <- as.character(Biobase::pData(es)[[field]])
  if (is.null(txt)) stop(row$gse, ": no pData column '", field, "'")
  grp <- dplyr::case_when(
    grepl(row$pluripotent_regex, txt, ignore.case = TRUE) ~ "hiPSC",
    grepl(row$somatic_regex,     txt, ignore.case = TRUE) ~ "MSC",
    TRUE ~ NA_character_)

  ok <- !is.na(grp)
  message("  labelled ", sum(ok), "/", length(grp), " samples  (",
          paste(names(table(grp[ok])), table(grp[ok]), sep = "=", collapse = " "), ")")
  if (sum(ok) < 4)
    warning(row$gse, ": fewer than 4 labelled samples - check your regexes ",
            "against pData; sample titles look like: ",
            paste(head(txt, 3), collapse = " | "))

  m <- m[, ok, drop = FALSE]
  colnames(m) <- paste0(row$gse, "_", colnames(m))
  list(expr = m,
       meta = tibble(sample = colnames(m), gse = row$gse, role = row$role,
                     group = factor(grp[ok], levels = c("MSC", "hiPSC"))))
}

parts <- lapply(seq_len(nrow(cohorts)), function(i) {
  out <- try(fetch_one(cohorts[i, ]), silent = TRUE)
  if (inherits(out, "try-error")) {
    warning("skipping ", cohorts$gse[i], ": ", conditionMessage(attr(out, "condition")))
    return(NULL)
  }
  out
})
parts <- Filter(Negate(is.null), parts)
if (!length(parts)) stop("no series could be loaded")

## ---- 4. merge ---------------------------------------------------------------------
common <- Reduce(intersect, lapply(parts, function(p) rownames(p$expr)))
message("genes shared across ", length(parts), " series: ", length(common))
if (length(common) < 5000)
  warning("fewer than 5,000 shared genes - the platforms may be too different; ",
          "consider dropping the most divergent series")

expr <- do.call(cbind, lapply(parts, function(p) p$expr[common, , drop = FALSE]))
meta <- dplyr::bind_rows(lapply(parts, `[[`, "meta"))
stopifnot(identical(colnames(expr), meta$sample))

## Quantile-normalise across the merged set, then remove the series effect while
## protecting the biological contrast.
expr <- limma::normalizeBetweenArrays(expr, method = "quantile")
if (dplyr::n_distinct(meta$gse) > 1) {
  mod  <- model.matrix(~ group, data = meta)
  expr <- sva::ComBat(dat = expr, batch = meta$gse, mod = mod)
}

## ---- 5. did the correction work? ----------------------------------------------
pc <- prcomp(t(expr), scale. = FALSE)
pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pc_df <- as.data.frame(pc$x[, 1:2]) |>
  tibble::rownames_to_column("sample") |>
  dplyr::left_join(meta, by = "sample")

p <- ggplot(pc_df, aes(PC1, PC2, colour = group, shape = gse)) +
  geom_point(size = 2) +
  scale_colour_manual(values = PAL_GROUP, name = NULL) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       shape = "Series",
       subtitle = "after quantile normalisation and ComBat; series should intermix")
save_fig(p, "FigS3_public_cohort_PCA", width = 120, height = 80)

saveRDS(list(expr = expr, meta = meta),
        file.path(DIR_RES, "public_cohort.rds"))

## The validation-set file that script 06 looks for.
val <- meta$role == "validation"
if (any(val)) {
  saveRDS(list(expr = expr[, val, drop = FALSE], group = meta$group[val]),
          file.path(DIR_RES, "external_validation_matrix.rds"))
  message("external validation set: ", sum(val), " samples")
} else {
  warning("no series marked role='validation' - script 06 will skip the ",
          "external ROC panel, and that panel is the one reviewers ask for")
}

message("public cohort: ", ncol(expr), " samples x ", nrow(expr), " genes")
write_csv(meta, file.path(DIR_RES, "public_cohort_metadata.csv"))
write_session_info("09_public_cohort")

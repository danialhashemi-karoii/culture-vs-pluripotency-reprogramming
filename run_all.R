## run_all.R -------------------------------------------------------------------
## One command runs the whole pipeline:
##   Rscript run_all.R
##
## Run a subset:
##   Rscript run_all.R 01 02 03
##
## Every step writes its own log to logs/. A step that fails does not stop the
## rest; the summary at the end says what passed, what failed and why.
## -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (!dir.exists("R"))
  stop("run this from the analysis/ directory (the one containing R/)")

dir.create("logs", showWarnings = FALSE)

STEPS <- tibble::tribble(
  ~id,   ~script,                          ~needs,
  "01",  "R/01_qc_normalise.R",            "data/CEL/*.CEL and data/design.csv",
  "02",  "R/02_dge.R",                     "step 01",
  "03",  "R/03_enrichment.R",              "step 02",
  "04",  "R/04_tf_activity.R",             "step 02, internet for decoupleR",
  "09",  "R/09_build_public_cohort.R",     "data/public_cohorts.csv, internet",
  "05",  "R/05_wgcna_public.R",            "step 09 (or runs on your arrays alone)",
  "06",  "R/06_machine_learning.R",        "step 02; step 09 for the external ROC",
  "07",  "R/07_singlecell_projection.R",   "data/sc_reprogramming.rds",
  "08",  "R/08_assemble_figures.R",        "the steps above"
)

if (length(args)) STEPS <- STEPS[STEPS$id %in% args, ]
if (!nrow(STEPS)) stop("no matching steps; ids are: 01 02 03 04 09 05 06 07 08")

run_step <- function(id, script, needs) {
  log <- file.path("logs", paste0(id, "_", format(Sys.time(), "%Y%m%d-%H%M%S"), ".log"))
  cat("\n", strrep("=", 70), "\n", sep = "")
  cat("STEP ", id, "  ", script, "\n", sep = "")
  cat("needs: ", needs, "\n", sep = "")
  cat("log:   ", log, "\n", sep = "")
  cat(strrep("=", 70), "\n", sep = "")

  t0  <- Sys.time()
  con <- file(log, open = "wt")
  sink(con, split = TRUE); sink(con, type = "message")
  res <- tryCatch({ source(script, echo = FALSE); "ok" },
                  error = function(e) paste("ERROR:", conditionMessage(e)))
  sink(type = "message"); sink(); close(con)

  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  if (identical(res, "ok")) {
    cat("  done in ", mins, " min\n", sep = "")
  } else {
    cat("  FAILED after ", mins, " min\n  ", res, "\n", sep = "")
  }
  tibble::tibble(step = id, script = script, status = res, minutes = mins,
                 log = log)
}

results <- purrr::pmap_dfr(STEPS, run_step)

## ---- summary -------------------------------------------------------------------
cat("\n", strrep("=", 70), "\n", sep = "")
cat("SUMMARY\n")
cat(strrep("=", 70), "\n", sep = "")
for (i in seq_len(nrow(results))) {
  r <- results[i, ]
  mark <- if (identical(r$status, "ok")) "PASS" else "FAIL"
  cat(sprintf("%-5s step %-3s %-32s %5.1f min\n", mark, r$step,
              basename(r$script), r$minutes))
  if (mark == "FAIL") cat("        ", r$status, "\n", sep = "")
}

readr::write_csv(results, file.path("logs", "run_summary.csv"))

figs <- list.files("figures", pattern = "\\.pdf$")
cat("\nfigures written: ", length(figs), "\n", sep = "")
if (length(figs)) cat(paste0("  ", figs, collapse = "\n"), "\n", sep = "")
cat("\ntables and models are in results/\n")

if (any(results$status != "ok")) {
  cat("\nRead the log of each failed step before re-running it:\n")
  cat(paste0("  ", results$log[results$status != "ok"], collapse = "\n"), "\n")
  quit(status = 1)
}

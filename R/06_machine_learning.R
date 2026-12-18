## 06_machine_learning.R -------------------------------------------------------
## Biomarker selection done defensibly: nested cross-validation, a competing
## model, a permuted-label null, and an EXTERNAL test cohort from GEO.
##
## Why: with two cleanly separated classes and a small n, any classifier reaches
## AUC near 1. Without the external test and the null model, the LASSO panel is
## overfitting, not biomarker discovery, and a reviewer will say so.
## Output: Figure 5.
## -----------------------------------------------------------------------------
source("R/00_setup.R")

suppressPackageStartupMessages({
  library(glmnet); library(caret); library(randomForest); library(pROC)
  library(Biobase); library(ggrepel)
})

eset <- readRDS(file.path(DIR_RES, "eset_rma.rds"))
y    <- factor(pData(eset)$group, levels = c("MSC", "hiPSC"))
X    <- t(exprs(eset))

## Restrict the feature space before modelling, and do it INSIDE the resampling
## loop below, never on the full data - filtering on all samples first leaks the
## labels and is the single most common flaw in these papers.
n_feat <- 2000

## ---- 1. nested cross-validation --------------------------------------------------
## Outer loop estimates performance; inner loop (cv.glmnet) picks lambda.
run_nested_cv <- function(X, y, folds = min(5, min(table(y))), repeats = 20) {
  out <- vector("list", repeats)
  for (r in seq_len(repeats)) {
    set.seed(SEED + r)
    idx <- caret::createFolds(y, k = folds, returnTrain = TRUE)
    preds <- lapply(seq_along(idx), function(i) {
      tr <- idx[[i]]; te <- setdiff(seq_along(y), tr)
      ## feature filter fitted on training samples only
      v  <- matrixStats::colVars(X[tr, , drop = FALSE])
      sel <- head(order(v, decreasing = TRUE), n_feat)
      cvf <- cv.glmnet(X[tr, sel, drop = FALSE], y[tr], family = "binomial",
                       alpha = 1, nfolds = min(5, length(tr) - 1),
                       type.measure = "deviance")
      p <- predict(cvf, newx = X[te, sel, drop = FALSE],
                   s = "lambda.1se", type = "response")[, 1]
      tibble(sample = rownames(X)[te], truth = y[te], prob = p, rep = r)
    })
    out[[r]] <- dplyr::bind_rows(preds)
  }
  dplyr::bind_rows(out)
}

cv_pred <- run_nested_cv(X, y)
auc_rep <- cv_pred |>
  dplyr::group_by(rep) |>
  dplyr::summarise(auc = as.numeric(pROC::auc(pROC::roc(truth, prob,
                                                        quiet = TRUE))),
                   .groups = "drop")
message(sprintf("nested CV AUC: %.3f (IQR %.3f-%.3f)",
                median(auc_rep$auc), quantile(auc_rep$auc, .25),
                quantile(auc_rep$auc, .75)))

## ---- 2. permuted-label null ---------------------------------------------------
null_auc <- vapply(1:50, function(i) {
  set.seed(SEED * 2 + i)
  yp <- sample(y)
  p  <- run_nested_cv(X, yp, repeats = 1)
  as.numeric(pROC::auc(pROC::roc(p$truth, p$prob, quiet = TRUE)))
}, numeric(1))

auc_df <- bind_rows(
  tibble(auc = auc_rep$auc, model = "True labels"),
  tibble(auc = null_auc,    model = "Permuted labels"))

p_null <- ggplot(auc_df, aes(auc, model, fill = model)) +
  geom_boxplot(width = 0.5, outlier.size = 0.4, linewidth = 0.3) +
  geom_vline(xintercept = 0.5, linetype = 2, linewidth = 0.25, colour = "grey50") +
  scale_fill_manual(values = c("True labels" = PAL_GROUP[["hiPSC"]],
                               "Permuted labels" = "grey75"), guide = "none") +
  labs(x = "Cross-validated AUC", y = NULL,
       subtitle = sprintf("empirical p = %.3f",
                          mean(null_auc >= median(auc_rep$auc))))
save_fig(p_null, "Fig5A_null_model", width = 85, height = 45)

## ---- 3. final model and coefficient path -------------------------------------------
v   <- matrixStats::colVars(X)
sel <- head(order(v, decreasing = TRUE), n_feat)
set.seed(SEED)
cvfit <- cv.glmnet(X[, sel], y, family = "binomial", alpha = 1,
                   nfolds = min(5, min(table(y))), type.measure = "deviance")
fit_full <- glmnet(X[, sel], y, family = "binomial", alpha = 1)

coefs <- coef(cvfit, s = "lambda.1se")
signature <- tibble(gene = rownames(coefs)[coefs[, 1] != 0],
                    coefficient = coefs[coefs[, 1] != 0, 1]) |>
  dplyr::filter(gene != "(Intercept)") |>
  dplyr::arrange(dplyr::desc(abs(coefficient)))
write_csv(signature, file.path(DIR_RES, "lasso_signature.csv"))
message("signature size: ", nrow(signature))

## deviance vs lambda
cv_df <- tibble(loglambda = log(cvfit$lambda), cvm = cvfit$cvm,
                lo = cvfit$cvlo, up = cvfit$cvup, nz = cvfit$nzero)
p_dev <- ggplot(cv_df, aes(loglambda, cvm)) +
  geom_errorbar(aes(ymin = lo, ymax = up), linewidth = 0.2, colour = "grey70",
                width = 0) +
  geom_point(size = 0.7, colour = "#C0392B") +
  geom_vline(xintercept = log(c(cvfit$lambda.min, cvfit$lambda.1se)),
             linetype = 2, linewidth = 0.25, colour = "grey30") +
  labs(x = expression(log(lambda)), y = "Partial likelihood deviance",
       subtitle = "dashed: lambda.min and lambda.1se")

## coefficient trajectories
beta_df <- as.matrix(fit_full$beta) |>
  as.data.frame() |>
  rownames_to_column("gene") |>
  pivot_longer(-gene, names_to = "step", values_to = "coef") |>
  dplyr::mutate(step = as.integer(sub("^s", "", step)),
                loglambda = log(fit_full$lambda)[step + 1]) |>
  dplyr::filter(gene %in% signature$gene)

p_path <- ggplot(beta_df, aes(loglambda, coef, colour = gene)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_line(linewidth = 0.4) +
  geom_text_repel(data = dplyr::slice_min(beta_df, loglambda, n = nrow(signature),
                                          by = gene),
                  aes(label = gene), size = 1.8, fontface = "italic",
                  segment.size = 0.2, direction = "y", hjust = 0) +
  scale_colour_manual(values = rep(PAL_QUAL, length.out = nrow(signature)),
                      guide = "none") +
  labs(x = expression(log(lambda)), y = "Coefficient")

save_fig(p_dev | p_path, "Fig5BC_lasso", width = 180, height = 65)

## ---- 4. competing model: random forest ---------------------------------------------
set.seed(SEED)
rf_ctrl <- caret::trainControl(method = "repeatedcv",
                               number = min(5, min(table(y))), repeats = 10,
                               classProbs = TRUE,
                               summaryFunction = caret::twoClassSummary,
                               savePredictions = "final")
rf <- caret::train(x = X[, sel], y = y, method = "rf", metric = "ROC",
                   trControl = rf_ctrl, ntree = 1000, importance = TRUE)

imp <- randomForest::importance(rf$finalModel, type = 1) |>
  as.data.frame() |> rownames_to_column("gene") |>
  dplyr::slice_max(MeanDecreaseAccuracy, n = 20) |>
  dplyr::mutate(gene = forcats::fct_reorder(gene, MeanDecreaseAccuracy))

p_imp <- ggplot(imp, aes(MeanDecreaseAccuracy, gene)) +
  geom_col(fill = PAL_GROUP[["MSC"]], width = 0.7) +
  labs(x = "Mean decrease in accuracy", y = NULL,
       subtitle = "random forest, 1,000 trees") +
  theme(axis.text.y = element_text(size = 6, face = "italic"))
save_fig(p_imp, "Fig5D_rf_importance", width = 85, height = 85)

## ---- 5. EXTERNAL validation ------------------------------------------------------
## EDIT: point this at a GEO series that is not part of training. Without this
## panel the machine-learning section does not belong in a high-IF paper.
EXT_FILE <- file.path(DIR_RES, "external_validation_matrix.rds")
if (file.exists(EXT_FILE)) {
  ext <- readRDS(EXT_FILE)      # list(expr = gene x sample matrix, group = factor)
  shared <- intersect(signature$gene, rownames(ext$expr))
  message("signature genes present externally: ", length(shared), "/",
          nrow(signature))
  Xe <- t(ext$expr[shared, , drop = FALSE])
  ## Re-fit on the shared genes so the model is applicable, then test once.
  set.seed(SEED)
  refit <- cv.glmnet(X[, shared, drop = FALSE], y, family = "binomial",
                     alpha = 1, nfolds = min(5, min(table(y))))
  pe <- predict(refit, newx = Xe, s = "lambda.1se", type = "response")[, 1]
  roc_e <- pROC::roc(ext$group, pe, levels = c("MSC", "hiPSC"), quiet = TRUE)
  ci_e  <- pROC::ci.auc(roc_e)

  roc_df <- tibble(fpr = 1 - roc_e$specificities, tpr = roc_e$sensitivities)
  p_roc <- ggplot(roc_df, aes(fpr, tpr)) +
    geom_abline(linetype = 2, linewidth = 0.25, colour = "grey60") +
    geom_path(linewidth = 0.6, colour = "#C0392B") +
    coord_equal() +
    labs(x = "1 - specificity", y = "Sensitivity",
         subtitle = sprintf("external cohort: AUC = %.3f (95%% CI %.3f-%.3f), n = %d",
                            as.numeric(roc_e$auc), ci_e[1], ci_e[3],
                            length(ext$group)))
  save_fig(p_roc, "Fig5E_external_ROC", width = 75, height = 75)
} else {
  warning("no external cohort found at ", EXT_FILE,
          " - do not report AUC as validated performance")
}

saveRDS(list(cvfit = cvfit, signature = signature, rf = rf,
             cv_auc = auc_rep, null_auc = null_auc),
        file.path(DIR_RES, "ml_models.rds"))
write_session_info("06_ml")

#!/usr/bin/env Rscript
#' Plain-R tests for the annuity FMV reconstruction.
#' Run from the repository root: Rscript tests/run_tests.R

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
root <- if (length(file_arg) > 0) {
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."))
} else {
  getwd()
}
for (f in c("generate_data.R", "preprocessing.R", "selection.R",
            "models.R", "intervals.R", "effects.R")) {
  source(file.path(root, "R", f))
}

n_pass <- 0
check <- function(condition, label) {
  if (!isTRUE(condition)) stop("FAILED: ", label)
  n_pass <<- n_pass + 1
  cat("PASS:", label, "\n")
}

## Data generation: structure, determinism, predictor count
tables <- generate_policy_tables(n = 2000, seed = 42)
tables_again <- generate_policy_tables(n = 2000, seed = 42)
check(identical(tables$valuation$fair_market_value,
                tables_again$valuation$fair_market_value),
      "synthetic generation is deterministic under a fixed seed")
check(length(predictor_names()) == 23, "exactly 23 candidate predictors")
check(all(predictor_names() %in%
            c(names(tables$admin), names(tables$valuation))),
      "all predictors present across source tables")
check(all(tables$valuation$fair_market_value > 0),
      "fair market values are positive")

## Merging and splitting
policies <- merge_policy_tables(tables$admin, tables$valuation)
check(nrow(policies) == 2000, "merge preserves all policies")
split <- split_train_test(policies, train_n = 1400, seed = 1)
check(nrow(split$train) == 1400 && nrow(split$test) == 600,
      "train/test split sizes")
check(length(intersect(split$train$policy_id,
                       split$test$policy_id)) == 0,
      "train and test ids are disjoint")

## Preprocessing: alignment, no missing values, no leakage of test levels
prep <- fit_preprocessor(split$train, predictor_names())
x_train <- transform_preprocessor(prep, split$train)
x_test <- transform_preprocessor(prep, split$test)
check(identical(colnames(x_train), colnames(x_test)),
      "design matrices are column-aligned")
check(!anyNA(x_train) && !anyNA(x_test),
      "imputation removes all missing values")
check(all(is.finite(x_train)), "design matrix is finite")

## Selection and evaluation on a known-signal problem
set.seed(7)
x <- matrix(rnorm(600 * 8), ncol = 8,
            dimnames = list(NULL, paste0("x", 1:8)))
y <- 3 * x[, 1] - 2 * x[, 3] + rnorm(600, sd = 0.5)
sel <- run_subset_selection(x, y, "exhaustive", nvmax = 5)
check(all(c("x1", "x3") %in% selected_variables(sel, 2)),
      "exhaustive search recovers the true two-variable subset")
fwd <- run_subset_selection(x, y, "forward", nvmax = 5)
check(all(c("x1", "x3") %in% selected_variables(fwd, 2)),
      "forward selection recovers the true two-variable subset")
model <- fit_subset_model(x, y, c("x1", "x3"))
pred <- predict_subset_model(model, x, c("x1", "x3"))
m <- regression_metrics(y, pred)
check(m["r_squared"] > 0.9, "metrics: R2 high on known-signal data")
check(abs(m["rmse"] - 0.5) < 0.1, "metrics: RMSE near true noise sd")

## CV procedure returns one row per subset size
cv <- cv_subset_procedure(x, y, "forward", nvmax = 4, folds = 3, seed = 3)
check(nrow(cv) == 4 && all(is.finite(cv$cv_rmse)),
      "CV procedure returns finite RMSE per size")

## Diagnostics run and return sane values
diag_out <- residual_diagnostics(model, x, c("x1", "x3"))
check(is.finite(diag_out$breusch_pagan_statistic),
      "Breusch-Pagan statistic computed")
check(all(diag_out$vif >= 1 - 1e-8), "VIFs are at least 1")

## Preprocessing variants (sensitivity-analysis options)
prep_none <- fit_preprocessor(split$train, predictor_names(),
                              winsor_prob = 0)
check(length(prep_none$winsor_limits) == 0,
      "winsor_prob = 0 disables winsorization")
prep_wide <- fit_preprocessor(split$train, predictor_names(),
                              winsor_prob = 0.025)
check(prep_wide$winsor_limits$premium_annual[2] <
        prep$winsor_limits$premium_annual[2],
      "larger winsorization tail gives tighter upper limit")
x_none <- transform_preprocessor(prep_none, split$train)
check(max(x_none[, "premium_annual"]) >=
        max(x_train[, "premium_annual"]),
      "no-winsorization design retains larger premium values")
prep_mean <- fit_preprocessor(split$train, predictor_names(),
                              impute = "mean")
x_mean <- transform_preprocessor(prep_mean, split$train)
check(!anyNA(x_mean) && identical(colnames(x_mean), colnames(x_train)),
      "mean imputation: aligned design with no missing values")
prep_ind <- fit_preprocessor(split$train, predictor_names(),
                             impute = "median_indicator")
x_ind <- transform_preprocessor(prep_ind, split$train)
check("withdrawal_rate_missing" %in% colnames(x_ind),
      "median+indicator adds a missingness-indicator column")
check(all(x_ind[, "withdrawal_rate_missing"] %in% c(0, 1)) &&
        sum(x_ind[, "withdrawal_rate_missing"]) ==
          sum(is.na(split$train$withdrawal_rate)),
      "missingness indicator matches raw missing pattern")
check(ncol(x_ind) == ncol(x_train) + length(prep_ind$indicator_vars),
      "indicator design adds exactly one column per affected variable")

## Penalized regression wrapper: reproducibility and sanity
set.seed(11)
xg <- matrix(rnorm(800 * 10), ncol = 10,
             dimnames = list(NULL, paste0("g", 1:10)))
yg <- 2 * xg[, 1] - xg[, 2] + rnorm(800, sd = 0.5)
lasso_a <- fit_glmnet_cv(xg, yg, alpha = 1, folds = 5, seed = 5)
lasso_b <- fit_glmnet_cv(xg, yg, alpha = 1, folds = 5, seed = 5)
check(identical(lasso_a$lambda_min, lasso_b$lambda_min),
      "glmnet wrapper is reproducible under a fixed seed")
check(identical(predict_glmnet_cv(lasso_a, xg),
                predict_glmnet_cv(lasso_b, xg)),
      "glmnet wrapper predictions are reproducible")
check(regression_metrics(yg, predict_glmnet_cv(lasso_a, xg))["r_squared"] >
        0.85,
      "lasso recovers known signal")
ridge <- fit_glmnet_cv(xg, yg, alpha = 0, folds = 5, seed = 5)
check(ridge$n_nonzero == 10, "ridge keeps all coefficients non-zero")
check(lasso_a$lambda_1se >= lasso_a$lambda_min,
      "lambda.1se is at least lambda.min")

## Fold construction and nested-CV integrity (no leakage / partition)
fold_id <- make_folds(103, folds = 5, seed = 2)
check(length(fold_id) == 103 && all(fold_id %in% 1:5),
      "make_folds assigns every row to a fold")
check(max(table(fold_id)) - min(table(fold_id)) <= 1,
      "make_folds fold sizes differ by at most one")
nested <- nested_cv_glmnet(xg, yg, alphas = c(0.5, 1), outer_folds = 4,
                           inner_folds = 4, seed = 3)
check(nrow(nested$summary) == 2 &&
        all(is.finite(nested$summary$pooled_rmse)),
      "nested CV returns finite pooled RMSE per alpha")
outer_sets <- split(seq_len(800), nested$outer_fold_id)
check(length(Reduce(intersect, outer_sets)) == 0 &&
        identical(sort(unlist(outer_sets, use.names = FALSE)), seq_len(800)),
      "nested-CV outer folds partition the data with no overlap")
check(all(nested$fold_results$n_test > 0) &&
        sum(nested$fold_results$n_test[nested$fold_results$alpha == 1]) ==
          800,
      "nested-CV outer folds score every row exactly once")
check(all(is.finite(nested$oof_predictions[["1"]])),
      "nested-CV out-of-fold predictions are finite")

## Spline GAM-style model: basis dimensions and extrapolation behavior
spline_vars <- c("g1", "g2", "g3")
spec <- fit_spline_spec(xg, spline_vars, df = 4)
z_spline <- spline_design(xg, spec)
check(ncol(z_spline) == ncol(xg) - length(spline_vars) +
        length(spline_vars) * 4,
      "spline design dimension: linear terms replaced by df-column bases")
check(all(paste0("g1_ns", 1:4) %in% colnames(z_spline)),
      "spline basis columns are named per variable")
spline_model <- fit_spline_model(xg, yg, spline_vars, df = 4)
check(identical(colnames(spline_design(xg[1:5, ], spec)),
                colnames(z_spline)),
      "spline basis aligns on new data")
check(all(is.finite(predict_spline_model(spline_model, xg * 3))),
      "spline predictions stay finite outside the training range")
set.seed(12)
x_nl <- matrix(runif(1000 * 4, -2, 2), ncol = 4,
               dimnames = list(NULL, paste0("h", 1:4)))
y_nl <- sin(2 * x_nl[, 1]) + x_nl[, 2] + rnorm(1000, sd = 0.2)
nl_model <- fit_spline_model(x_nl, y_nl, c("h1", "h2"), df = 5)
check(regression_metrics(y_nl, predict_spline_model(nl_model, x_nl))[
        "r_squared"] > 0.9,
      "spline model captures a known nonlinear effect")

## Interaction search recovers a true interaction, BIC path decreases
set.seed(13)
xi <- matrix(rnorm(1200 * 6), ncol = 6,
             dimnames = list(NULL, paste0("v", 1:6)))
yi <- xi[, 1] + xi[, 2] + 2.5 * xi[, 1] * xi[, 2] + rnorm(1200, sd = 0.5)
inter <- fit_interaction_search(xi, yi, base_vars = paste0("v", 1:6),
                                max_interactions = 4)
check("v1 x v2" %in% inter$selected_names,
      "interaction search recovers the true interaction")
check(all(diff(inter$bic_path) < 0),
      "interaction-search BIC path is strictly decreasing")
check(regression_metrics(yi, predict_interaction_search(inter, xi))[
        "r_squared"] > 0.9,
      "interaction model fits known interaction signal")
check(length(predict_interaction_search(inter, xi[1, , drop = FALSE])) == 1,
      "interaction prediction works for a single row")

## Generic CV and learning-curve procedures
cv_proc <- cross_validate_procedure(
  xg, yg,
  function(x_tr, y_tr, x_te) {
    predict_glmnet_cv(fit_glmnet_cv(x_tr, y_tr, alpha = 1, seed = 1), x_te)
  },
  folds = 4, seed = 4)
check(is.finite(cv_proc$metrics[["rmse"]]) &&
        length(cv_proc$oof_predictions) == 800,
      "generic CV returns pooled metrics and OOF predictions")
lc <- learning_curve(
  xg, yg, xg, yg,
  function(x_tr, y_tr, x_te) {
    predict_glmnet_cv(fit_glmnet_cv(x_tr, y_tr, alpha = 1, seed = 1), x_te)
  },
  sizes = c(200, 800), reps = 2, seed = 6)
check(nrow(lc) == 2 && all(is.finite(lc$mean_test_rmse)) &&
        lc$reps[lc$train_size == 800] == 1,
      "learning curve returns one finite row per training size")

## Split-conformal intervals: exact quantile, coverage on exchangeable data
check(conformal_quantile(1:100, alpha = 0.1) == 91,
      "conformal quantile uses the ceil((n+1)(1-alpha)) rank")
set.seed(21)
n_cal <- 2000
n_new <- 5000
cal_resid <- rnorm(n_cal, sd = 2)
new_actual <- rnorm(n_new, sd = 2)
intervals90 <- conformal_interval(rep(0, n_new), cal_resid, alpha = 0.10)
cov90 <- interval_coverage(new_actual, intervals90)
check(cov90[["coverage"]] > 0.87 && cov90[["coverage"]] < 0.93,
      "90% conformal interval covers ~90% of exchangeable new data")
intervals95 <- conformal_interval(rep(0, n_new), cal_resid, alpha = 0.05)
check(interval_coverage(new_actual, intervals95)[["mean_width"]] >
        cov90[["mean_width"]],
      "95% conformal interval is wider than the 90% interval")
check(all(intervals90$lower <= intervals90$prediction &
            intervals90$prediction <= intervals90$upper),
      "conformal intervals bracket their point predictions")
by_group <- conformal_coverage_by_group(new_actual, intervals90, groups = 4)
check(nrow(by_group) == 1 || sum(by_group$n) == n_new,
      "coverage-by-group accounts for all observations")

## Partial dependence: shape sanity where the DGP implies monotonicity.
## Synthetic FMV increases with account value, so the PDP of a fitted
## model over account_value should be increasing overall.
y_train_small <- split$train$fair_market_value
pdp_model <- fit_spline_model(
  x_train, y_train_small,
  spline_vars = c("age", "log_account_value", "log_premium"), df = 4)
pdp <- partial_dependence(
  function(mat) predict_spline_model(pdp_model, mat),
  prep, split$train, "account_value", sample_n = 800, seed = 8)
check(nrow(pdp) >= 10 && all(is.finite(pdp$mean_prediction)),
      "partial dependence returns a finite curve")
check(pdp$mean_prediction[nrow(pdp)] > pdp$mean_prediction[1],
      "PDP: predicted FMV is higher at large than small account values")
check(stats::cor(pdp$grid_value, pdp$mean_prediction,
                 method = "spearman") > 0.9,
      "PDP: account-value effect is monotone increasing (Spearman > 0.9)")
check(abs(mean(pdp$mean_prediction_centered)) < 1e-8,
      "PDP centered curve has mean zero")

## Sensitivity pipeline runs end-to-end on the synthetic split
sens <- sensitivity_analysis(split$train, split$test, predictor_names(),
                             winsor_probs = c(0, 0.005),
                             impute_strategies = c("median",
                                                   "median_indicator"),
                             seed = 9)
check(nrow(sens) == 4 && all(is.finite(sens$test_rmse)),
      "sensitivity pipeline returns finite test RMSE per configuration")
check(sens$n_design_terms[sens$impute == "median_indicator"][1] >
        sens$n_design_terms[sens$impute == "median"][1],
      "sensitivity: indicator strategy adds design terms")


cat(sprintf("\nAll %d tests passed.\n", n_pass))

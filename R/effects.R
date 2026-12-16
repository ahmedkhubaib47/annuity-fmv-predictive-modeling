#' Effect plots and preprocessing sensitivity analysis
#'
#' Partial-dependence-style effects are computed on the *raw* predictor
#' scale: a raw variable is set to each grid value for a sample of
#' training policies, the modified records are pushed through the fitted
#' preprocessor (so engineered terms such as log account value and
#' interactions stay internally consistent), and the model's predictions
#' are averaged. This avoids the incoherence of varying one design-matrix
#' column while holding its own transformations fixed.
#'
#' The sensitivity analysis refits one fixed model class under every
#' combination of winsorisation threshold and imputation strategy, with
#' preprocessing statistics re-estimated on the training data each time,
#' so differences in test RMSE are attributable to preprocessing alone.

#' Partial-dependence curve for one raw predictor.
#'
#' @param predict_design Function mapping a preprocessed design matrix to
#'   point predictions.
#' @param prep Fitted preprocessor (see `R/preprocessing.R`).
#' @param train_df Raw training data frame.
#' @param variable Raw predictor name to vary.
#' @param grid Grid values; default is 25 quantiles of the training
#'   distribution between the 2nd and 98th percentiles.
#' @param sample_n Number of training rows averaged over (seeded sample;
#'   use `Inf` for all rows).
#' @param seed Seed for the row sample.
#' @return Data frame with `variable`, `grid_value`, `mean_prediction`,
#'   and `mean_prediction_centered` (relative to the grid average, the
#'   usual PDP centring for comparing shapes across variables).
partial_dependence <- function(predict_design, prep, train_df, variable,
                               grid = NULL, sample_n = 2000,
                               seed = 20261214) {
  stopifnot(variable %in% names(train_df),
            is.numeric(train_df[[variable]]))
  if (is.null(grid)) {
    grid <- unique(as.numeric(stats::quantile(
      train_df[[variable]],
      probs = seq(0.02, 0.98, length.out = 25),
      na.rm = TRUE, names = FALSE)))
  }
  rows <- train_df
  if (is.finite(sample_n) && sample_n < nrow(train_df)) {
    set.seed(seed)
    rows <- train_df[sample.int(nrow(train_df), sample_n), ]
  }
  mean_prediction <- vapply(grid, function(value) {
    modified <- rows
    modified[[variable]] <- value
    mean(predict_design(transform_preprocessor(prep, modified)))
  }, numeric(1))
  data.frame(variable = variable, grid_value = grid,
             mean_prediction = mean_prediction,
             mean_prediction_centered = mean_prediction -
               mean(mean_prediction),
             stringsAsFactors = FALSE)
}

#' Sensitivity of test RMSE to preprocessing choices, fixed model class.
#'
#' @param train_df,test_df Raw training/test data frames (with response).
#' @param predictors Candidate predictor names.
#' @param response Response column name.
#' @param winsor_probs Winsorisation tail probabilities to try; 0 means
#'   no winsorisation.
#' @param impute_strategies Imputation strategies passed to
#'   [fit_preprocessor()].
#' @param alpha Elastic-net mixing parameter of the fixed model class
#'   (penalised regression with inner-CV lambda, so the comparison is not
#'   confounded by subset-selection instability).
#' @param seed Seed for the glmnet inner fold assignments (held constant
#'   across configurations).
#' @return Data frame with one row per configuration: winsorisation
#'   threshold, imputation strategy, design terms, chosen lambda,
#'   non-zero coefficients, and test RMSE/MAE/R2.
sensitivity_analysis <- function(train_df, test_df, predictors,
                                 response = "fair_market_value",
                                 winsor_probs = c(0, 0.005, 0.01, 0.025),
                                 impute_strategies = c("median", "mean",
                                                       "median_indicator"),
                                 alpha = 0.5, seed = 20261214) {
  y_train <- train_df[[response]]
  y_test <- test_df[[response]]
  rows <- list()
  for (wp in winsor_probs) {
    for (impute in impute_strategies) {
      prep <- fit_preprocessor(train_df, predictors, winsor_prob = wp,
                               impute = impute)
      x_train <- transform_preprocessor(prep, train_df)
      x_test <- transform_preprocessor(prep, test_df)
      model <- fit_glmnet_cv(x_train, y_train, alpha = alpha, seed = seed)
      metrics <- regression_metrics(
        y_test, predict_glmnet_cv(model, x_test))
      rows[[length(rows) + 1]] <- data.frame(
        winsor_prob = wp,
        winsor_label = if (wp == 0) "none" else sprintf("%.1f%%", 100 * wp),
        impute = impute,
        n_design_terms = ncol(x_train),
        lambda_min = model$lambda_min,
        n_nonzero = model$n_nonzero,
        test_rmse = metrics[["rmse"]],
        test_mae = metrics[["mae"]],
        test_r_squared = metrics[["r_squared"]],
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

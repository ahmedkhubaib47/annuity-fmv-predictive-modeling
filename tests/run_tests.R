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
for (f in c("generate_data.R", "preprocessing.R", "selection.R")) {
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

cat(sprintf("\nAll %d tests passed.\n", n_pass))

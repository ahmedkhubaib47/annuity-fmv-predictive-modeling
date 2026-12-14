#' Variable selection and model evaluation
#'
#' Two selection strategies are compared, as in the original project:
#' exhaustive best-subset selection (leaps branch-and-bound) and forward
#' stepwise selection. Subset size is chosen by BIC and by cross-validation
#' of the full selection procedure (selection is repeated inside each fold,
#' so the CV estimate is not optimistically biased by pre-selection).

#' Run subset selection for one method.
#'
#' @param x Numeric design matrix (no intercept column).
#' @param y Response vector.
#' @param method "exhaustive" or "forward".
#' @param nvmax Maximum subset size.
#' @return A list with the regsubsets summary and a per-size table
#'   (RSS, adjusted R2, BIC, Cp).
run_subset_selection <- function(x, y, method = c("exhaustive", "forward"),
                                 nvmax = 15) {
  method <- match.arg(method)
  fit <- leaps::regsubsets(x = x, y = y, nvmax = nvmax, method = method,
                           really.big = TRUE)
  s <- summary(fit)
  n <- length(y)
  rss <- s$rss
  k <- seq_along(rss)
  bic <- n * log(rss / n) + (k + 1) * log(n)
  list(
    fit = fit, summary = s, method = method,
    table = data.frame(size = k, rss = rss, adjr2 = s$adjr2,
                       bic = bic, cp = s$cp)
  )
}

#' Variable names in the best subset of a given size.
selected_variables <- function(selection, size) {
  vars <- selection$summary$which[size, ]
  names(vars)[vars][-1]  # drop intercept
}

#' Fit an OLS model on a chosen subset and return the lm object.
fit_subset_model <- function(x, y, variables) {
  df <- data.frame(y = y, x[, variables, drop = FALSE],
                   check.names = FALSE)
  lm(y ~ ., data = df)
}

#' Predict from a subset model on a new design matrix.
predict_subset_model <- function(model, x, variables) {
  df <- as.data.frame(x[, variables, drop = FALSE], check.names = FALSE)
  as.numeric(predict(model, newdata = df))
}

#' K-fold cross-validation of the selection procedure.
#'
#' Within each fold the subset search is re-run on the fold-training data
#' and every subset size is evaluated on the held-out fold.
#'
#' @return Data frame with mean CV RMSE by subset size.
cv_subset_procedure <- function(x, y, method, nvmax = 15, folds = 5,
                                seed = 20261214) {
  set.seed(seed)
  fold_id <- sample(rep(seq_len(folds), length.out = length(y)))
  sse <- matrix(0, nrow = folds, ncol = nvmax)
  counts <- integer(folds)
  for (f in seq_len(folds)) {
    tr <- fold_id != f
    te <- !tr
    counts[f] <- sum(te)
    sel <- run_subset_selection(x[tr, , drop = FALSE], y[tr],
                                method = method, nvmax = nvmax)
    for (size in seq_len(nvmax)) {
      vars <- selected_variables(sel, size)
      model <- fit_subset_model(x[tr, , drop = FALSE], y[tr], vars)
      pred <- predict_subset_model(model, x[te, , drop = FALSE], vars)
      sse[f, size] <- sum((y[te] - pred)^2)
    }
  }
  data.frame(size = seq_len(nvmax),
             cv_rmse = sqrt(colSums(sse) / sum(counts)))
}

#' Regression performance metrics.
regression_metrics <- function(actual, predicted) {
  resid <- actual - predicted
  c(
    rmse = sqrt(mean(resid^2)),
    mae = mean(abs(resid)),
    r_squared = 1 - sum(resid^2) / sum((actual - mean(actual))^2),
    mean_bias = mean(predicted - actual)
  )
}

#' Residual diagnostics for a fitted subset model.
#'
#' Includes a Breusch-Pagan heteroskedasticity test (auxiliary regression
#' of squared residuals), Shapiro-Wilk normality on a 5,000-residual
#' sample, maximum Cook's distance, and variance inflation factors.
residual_diagnostics <- function(model, x, variables) {
  resid <- residuals(model)
  fitted_vals <- fitted(model)
  n <- length(resid)

  aux <- lm(I(resid^2) ~ fitted_vals)
  bp_stat <- n * summary(aux)$r.squared
  bp_p <- pchisq(bp_stat, df = 1, lower.tail = FALSE)

  set.seed(20261214)
  sw <- shapiro.test(sample(resid, size = min(5000, n)))

  cooks <- cooks.distance(model)

  # VIFs from the inverse correlation matrix of selected predictors.
  xs <- x[, variables, drop = FALSE]
  vif <- tryCatch(diag(solve(cor(xs))), error = function(e) {
    setNames(rep(NA_real_, length(variables)), variables)
  })

  list(
    breusch_pagan_statistic = unname(bp_stat),
    breusch_pagan_p_value = unname(bp_p),
    shapiro_wilk_statistic = unname(sw$statistic),
    shapiro_wilk_p_value = sw$p.value,
    max_cooks_distance = max(cooks),
    n_cooks_above_4_over_n = sum(cooks > 4 / n),
    residual_sd = sd(resid),
    vif = vif
  )
}

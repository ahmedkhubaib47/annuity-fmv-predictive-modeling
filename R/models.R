#' Additional model classes for the annuity FMV comparison
#'
#' Beyond the original exhaustive best-subset and forward-selection OLS
#' models (see `R/selection.R`), this module implements, on exactly the
#' same preprocessed design matrix and train/test split:
#' \itemize{
#'   \item penalized regression (ridge / elastic-net / lasso) via
#'     `glmnet::cv.glmnet`, with the penalty chosen by inner cross-validation;
#'   \item a spline GAM-style OLS model: natural cubic spline bases
#'     (`splines::ns`) for key continuous predictors plus linear main
#'     effects for every remaining design term;
#'   \item a BIC-guided forward search over pairwise interactions of the
#'     strongest main effects, on top of those main effects;
#'   \item nested cross-validation for the penalized models (outer folds
#'     give an honest error estimate; inner folds choose lambda), generic
#'     K-fold cross-validation of any fit/predict procedure, and learning
#'     curves (test error against training-set size).
#' }
#' Every procedure refits all of its tuning/selection steps inside each
#' training fold, so no held-out information leaks into model choice.

#' Balanced K-fold assignment.
#'
#' @param n Number of observations.
#' @param folds Number of folds.
#' @param seed Random seed.
#' @return Integer vector of length `n` with values in `1:folds`; fold
#'   sizes differ by at most one and the folds partition `1:n`.
make_folds <- function(n, folds = 5, seed = 20261214) {
  stopifnot(n >= folds, folds >= 2)
  set.seed(seed)
  sample(rep(seq_len(folds), length.out = n))
}

#' Fit penalized regression with cross-validated penalty.
#'
#' Thin, reproducible wrapper around `glmnet::cv.glmnet`: fold assignments
#' are generated from `seed` and passed explicitly, predictors are
#' standardized by glmnet (coefficients returned on the original scale),
#' and the lambda minimizing inner-CV mean squared error is selected
#' (`lambda.min`; `lambda.1se` is recorded for reference).
#'
#' @param x Numeric design matrix (no intercept column).
#' @param y Response vector.
#' @param alpha Elastic-net mixing parameter: 0 = ridge, 1 = lasso.
#' @param folds Number of inner CV folds for lambda selection.
#' @param seed Seed for the inner fold assignment.
#' @return List with the cv.glmnet fit, chosen lambda, and the number of
#'   non-zero coefficients at that lambda.
fit_glmnet_cv <- function(x, y, alpha = 1, folds = 5, seed = 20261214) {
  fold_id <- make_folds(length(y), folds = folds, seed = seed)
  fit <- glmnet::cv.glmnet(x = x, y = y, alpha = alpha, foldid = fold_id,
                           type.measure = "mse", standardize = TRUE)
  coefs <- as.numeric(stats::coef(fit, s = "lambda.min"))[-1]
  list(fit = fit, alpha = alpha, lambda_min = fit$lambda.min,
       lambda_1se = fit$lambda.1se,
       n_nonzero = sum(coefs != 0), fold_id = fold_id)
}

#' Predict from a [fit_glmnet_cv()] model at `lambda.min`.
predict_glmnet_cv <- function(model, x) {
  as.numeric(stats::predict(model$fit, newx = x, s = "lambda.min"))
}

#' Nested cross-validation for penalized regression.
#'
#' Outer folds are never used for lambda selection: within each outer
#' training set, lambda is chosen by inner K-fold CV (`cv.glmnet`), the
#' model is refitted on the outer training set at that lambda, and the
#' untouched outer fold is scored. The pooled outer-fold RMSE is therefore
#' an honest estimate of the whole tuning procedure's error, unlike the
#' inner-CV minimum, which is optimistically biased by selection.
#'
#' @param x Numeric design matrix (training data only; the held-out test
#'   set must not be passed here).
#' @param y Response vector.
#' @param alphas Elastic-net mixing parameters to evaluate.
#' @param outer_folds,inner_folds Fold counts.
#' @param seed Base seed; outer folds use `seed`, inner folds `seed + fold`.
#' @return List with `summary` (one row per alpha: pooled outer RMSE/MAE,
#'   mean fold RMSE and its SD, mean chosen lambda, mean non-zero count),
#'   `fold_results` (one row per alpha x outer fold), `outer_fold_id`
#'   (the partition of `1:nrow(x)`, returned so callers/tests can verify
#'   fold integrity), and `oof_predictions` per alpha.
nested_cv_glmnet <- function(x, y, alphas = c(0, 0.5, 1), outer_folds = 5,
                             inner_folds = 5, seed = 20261214) {
  n <- length(y)
  outer_fold_id <- make_folds(n, folds = outer_folds, seed = seed)
  fold_rows <- list()
  oof <- list()
  for (alpha in alphas) {
    pred_oof <- numeric(n)
    for (f in seq_len(outer_folds)) {
      tr <- outer_fold_id != f
      te <- !tr
      model <- fit_glmnet_cv(x[tr, , drop = FALSE], y[tr], alpha = alpha,
                             folds = inner_folds, seed = seed + f)
      pred <- predict_glmnet_cv(model, x[te, , drop = FALSE])
      pred_oof[te] <- pred
      m <- regression_metrics(y[te], pred)
      fold_rows[[length(fold_rows) + 1]] <- data.frame(
        alpha = alpha, outer_fold = f, n_test = sum(te),
        rmse = m[["rmse"]], mae = m[["mae"]],
        lambda_min = model$lambda_min, n_nonzero = model$n_nonzero)
    }
    oof[[as.character(alpha)]] <- pred_oof
  }
  fold_results <- do.call(rbind, fold_rows)
  summary_rows <- lapply(alphas, function(alpha) {
    sub <- fold_results[fold_results$alpha == alpha, ]
    pooled <- regression_metrics(y, oof[[as.character(alpha)]])
    data.frame(alpha = alpha,
               pooled_rmse = pooled[["rmse"]],
               pooled_mae = pooled[["mae"]],
               pooled_r_squared = pooled[["r_squared"]],
               mean_fold_rmse = mean(sub$rmse),
               sd_fold_rmse = stats::sd(sub$rmse),
               mean_lambda_min = mean(sub$lambda_min),
               mean_n_nonzero = mean(sub$n_nonzero))
  })
  list(summary = do.call(rbind, summary_rows),
       fold_results = fold_results,
       outer_fold_id = outer_fold_id,
       oof_predictions = oof)
}

# Internal: OLS via QR with aliased-column dropping, so spline/interaction
# designs with collinear columns still give well-defined predictions.
.fit_ols_matrix <- function(z, y) {
  design <- cbind(`(Intercept)` = 1, z)
  qr_design <- qr(design)
  keep <- sort(qr_design$pivot[seq_len(qr_design$rank)])
  kept <- design[, keep, drop = FALSE]
  beta <- as.numeric(qr.coef(qr(kept), y))
  beta[is.na(beta)] <- 0
  fitted <- as.numeric(kept %*% beta)
  list(keep = keep, beta = beta, columns = colnames(design),
       fitted = fitted, residuals = y - fitted,
       rss = sum((y - fitted)^2), rank = qr_design$rank)
}

.predict_ols_matrix <- function(model, z) {
  design <- cbind(`(Intercept)` = 1, z)
  stopifnot(identical(colnames(design), model$columns))
  as.numeric(design[, model$keep, drop = FALSE] %*% model$beta)
}

#' Natural cubic spline basis specification fitted on training data.
#'
#' Records interior knots (training quantiles) and boundary knots
#' (training range) for each spline variable so the identical basis can be
#' evaluated on new data via `splines::ns(..., knots, Boundary.knots)`.
#'
#' @param x Numeric design matrix.
#' @param spline_vars Columns of `x` to expand with spline bases.
#' @param df Degrees of freedom per spline basis (columns per variable).
#' @return Named list of per-variable knot specifications.
fit_spline_spec <- function(x, spline_vars, df = 4) {
  stopifnot(all(spline_vars %in% colnames(x)), df >= 1)
  spec <- lapply(spline_vars, function(v) {
    basis <- splines::ns(x[, v], df = df)
    list(knots = attr(basis, "knots"),
         boundary_knots = attr(basis, "Boundary.knots"), df = df)
  })
  names(spec) <- spline_vars
  spec
}

#' Build the spline-GAM design: spline bases replace the linear terms of
#' `spline_vars`; every other column of `x` enters linearly.
#'
#' @param x Numeric design matrix.
#' @param spec Output of [fit_spline_spec()].
#' @return Numeric matrix with `ncol(x) - length(spec) + sum(df)` columns.
spline_design <- function(x, spec) {
  linear_vars <- setdiff(colnames(x), names(spec))
  blocks <- list(x[, linear_vars, drop = FALSE])
  for (v in names(spec)) {
    basis <- splines::ns(x[, v], knots = spec[[v]]$knots,
                         Boundary.knots = spec[[v]]$boundary_knots)
    colnames(basis) <- paste0(v, "_ns", seq_len(ncol(basis)))
    blocks[[length(blocks) + 1]] <- basis
  }
  do.call(cbind, blocks)
}

#' Fit the spline GAM-style model (OLS on the spline design).
#'
#' @param x Numeric design matrix.
#' @param y Response vector.
#' @param spline_vars Columns expanded with natural cubic splines.
#' @param df Spline degrees of freedom per variable.
fit_spline_model <- function(x, y, spline_vars, df = 4) {
  spec <- fit_spline_spec(x, spline_vars, df = df)
  z <- spline_design(x, spec)
  ols <- .fit_ols_matrix(z, y)
  list(spec = spec, spline_vars = spline_vars, df = df, ols = ols,
       design_columns = colnames(z))
}

#' Predict from a [fit_spline_model()] model.
predict_spline_model <- function(model, x) {
  .predict_ols_matrix(model$ols, spline_design(x, model$spec))
}

#' BIC-guided forward search over pairwise interactions.
#'
#' Starts from the main effects in `base_vars` and greedily adds the
#' pairwise interaction (among `base_vars`) that most reduces BIC,
#' stopping when no candidate improves BIC or `max_interactions` have
#' been added. Main effects are training-standardized before forming
#' products, which keeps the design well conditioned when raw variables
#' are on very different scales (e.g. account value vs rates); the
#' centring/scaling constants are stored for prediction.
#'
#' Implementation note: all candidate interaction columns are built once
#' and subset RSS values are computed from the Gram matrix
#' `crossprod(Z)` / `crossprod(Z, y)`, so each greedy step solves only
#' small (<= 1 + length(base_vars) + max_interactions) linear systems
#' instead of refitting OLS on the full data for every candidate.
#'
#' @param x Numeric design matrix.
#' @param y Response vector.
#' @param base_vars Main-effect columns always included; interactions are
#'   searched among these.
#' @param max_interactions Maximum number of interactions to add.
#' @return List with selected interaction pairs, the BIC path (starting
#'   BIC plus one value per accepted interaction), standardization
#'   constants, and OLS coefficients on the standardized design.
fit_interaction_search <- function(x, y, base_vars, max_interactions = 12) {
  stopifnot(all(base_vars %in% colnames(x)), length(base_vars) >= 2)
  centers <- colMeans(x[, base_vars, drop = FALSE])
  scales <- apply(x[, base_vars, drop = FALSE], 2, stats::sd)
  scales[scales == 0 | is.na(scales)] <- 1
  standardise <- function(mat) {
    sweep(sweep(mat[, base_vars, drop = FALSE], 2, centers, "-"),
          2, scales, "/")
  }
  pairs <- utils::combn(base_vars, 2, simplify = FALSE)
  pair_names <- vapply(pairs, function(p) paste(p, collapse = " x "),
                       character(1))

  z_base <- standardise(x)
  z_inter <- do.call(cbind, lapply(pairs, function(p) {
    z_base[, p[1]] * z_base[, p[2]]
  }))
  colnames(z_inter) <- pair_names
  z_all <- cbind(`(Intercept)` = 1, z_base, z_inter)
  gram <- crossprod(z_all)
  zty <- as.numeric(crossprod(z_all, y))
  yty <- sum(y^2)
  n <- length(y)
  base_idx <- seq_len(1 + length(base_vars))

  rss_for <- function(idx) {
    beta <- tryCatch(solve(gram[idx, idx, drop = FALSE], zty[idx]),
                     error = function(e) NULL)
    if (is.null(beta)) return(Inf)
    max(yty - sum(beta * zty[idx]), .Machine$double.eps)
  }
  bic_for <- function(idx) n * log(rss_for(idx) / n) + length(idx) * log(n)

  selected_idx <- integer(0)          # indices into `pairs`
  current_bic <- bic_for(base_idx)
  bic_path <- current_bic
  remaining <- seq_along(pairs)
  while (length(selected_idx) < max_interactions &&
         length(remaining) > 0) {
    candidate_bics <- vapply(remaining, function(i) {
      bic_for(c(base_idx, 1 + length(base_vars) + c(selected_idx, i)))
    }, numeric(1))
    best <- which.min(candidate_bics)
    if (candidate_bics[best] >= current_bic) break
    selected_idx <- c(selected_idx, remaining[best])
    remaining <- remaining[-best]
    current_bic <- candidate_bics[best]
    bic_path <- c(bic_path, current_bic)
  }

  final_idx <- c(base_idx, 1 + length(base_vars) + selected_idx)
  beta <- as.numeric(solve(gram[final_idx, final_idx, drop = FALSE],
                           zty[final_idx]))
  names(beta) <- colnames(z_all)[final_idx]
  fitted <- as.numeric(z_all[, final_idx, drop = FALSE] %*% beta)
  list(base_vars = base_vars,
       selected = pairs[selected_idx],
       selected_names = pair_names[selected_idx],
       bic_path = bic_path, centers = centers, scales = scales,
       coefficients = beta, fitted = fitted, residuals = y - fitted,
       rss = sum((y - fitted)^2))
}

#' Predict from a [fit_interaction_search()] model.
predict_interaction_search <- function(model, x) {
  z_base <- sweep(sweep(x[, model$base_vars, drop = FALSE], 2,
                        model$centers, "-"), 2, model$scales, "/")
  z <- cbind(`(Intercept)` = 1, z_base)
  if (length(model$selected) > 0) {
    inter <- do.call(cbind, lapply(model$selected, function(p) {
      z_base[, p[1]] * z_base[, p[2]]
    }))
    colnames(inter) <- model$selected_names
    z <- cbind(z, inter)
  }
  stopifnot(identical(colnames(z), names(model$coefficients)))
  as.numeric(z %*% model$coefficients)
}

#' K-fold cross-validation of an arbitrary fit/predict procedure.
#'
#' @param x Numeric design matrix (training data only).
#' @param y Response vector.
#' @param fit_predict Function `(x_train, y_train, x_test)` returning
#'   predictions for `x_test`; it must redo any tuning/selection using
#'   only the training rows it is given.
#' @param folds Number of folds.
#' @param seed Fold-assignment seed.
#' @return List with pooled out-of-fold metrics, per-fold RMSE, the fold
#'   assignment, and out-of-fold predictions.
cross_validate_procedure <- function(x, y, fit_predict, folds = 5,
                                     seed = 20261214) {
  fold_id <- make_folds(length(y), folds = folds, seed = seed)
  pred_oof <- numeric(length(y))
  fold_rmse <- numeric(folds)
  for (f in seq_len(folds)) {
    tr <- fold_id != f
    te <- !tr
    pred <- fit_predict(x[tr, , drop = FALSE], y[tr],
                        x[te, , drop = FALSE])
    pred_oof[te] <- pred
    fold_rmse[f] <- regression_metrics(y[te], pred)[["rmse"]]
  }
  list(metrics = regression_metrics(y, pred_oof), fold_rmse = fold_rmse,
       fold_id = fold_id, oof_predictions = pred_oof)
}

#' Learning curve: held-out test RMSE against training-set size.
#'
#' For each size, `reps` random subsamples of the training data are drawn
#' (seeded), the procedure is refitted from scratch on each subsample
#' (including any tuning/selection inside `fit_predict`), and test RMSE
#' is recorded. The full training set is always included as the largest
#' size when requested.
#'
#' @param x_train,y_train Training design/response.
#' @param x_test,y_test Held-out test design/response (scoring only).
#' @param fit_predict Function `(x_train, y_train, x_test)` returning
#'   test predictions.
#' @param sizes Training-set sizes to evaluate.
#' @param reps Subsamples per size (ignored for the full-size point,
#'   which is deterministic given the procedure).
#' @param seed Base seed.
#' @return Data frame with one row per size: mean/SD test RMSE across reps.
learning_curve <- function(x_train, y_train, x_test, y_test, fit_predict,
                           sizes = c(500, 1000, 2000, 3500, 5000, 7000),
                           reps = 3, seed = 20261214) {
  n <- length(y_train)
  stopifnot(all(sizes <= n), all(sizes >= 50))
  rows <- lapply(sizes, function(size) {
    n_reps <- if (size == n) 1 else reps
    rmses <- vapply(seq_len(n_reps), function(r) {
      set.seed(seed + size + r)
      idx <- if (size == n) seq_len(n) else sample.int(n, size)
      pred <- fit_predict(x_train[idx, , drop = FALSE], y_train[idx],
                          x_test)
      regression_metrics(y_test, pred)[["rmse"]]
    }, numeric(1))
    data.frame(train_size = size, reps = n_reps,
               mean_test_rmse = mean(rmses),
               sd_test_rmse = if (n_reps > 1) stats::sd(rmses) else 0)
  })
  do.call(rbind, rows)
}

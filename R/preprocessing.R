#' Merging and preprocessing for the annuity FMV model
#'
#' The preprocessor is fitted on training data only (medians, modes,
#' winsorization limits and factor levels), then applied unchanged to the
#' test set, so no information leaks from test into training.

#' Merge the administration and valuation source tables on policy id.
#'
#' @param admin Policy administration table.
#' @param valuation Valuation table containing the response.
#' @return Merged data frame, one row per policy.
merge_policy_tables <- function(admin, valuation) {
  stopifnot(!anyDuplicated(admin$policy_id),
            !anyDuplicated(valuation$policy_id))
  merged <- merge(admin, valuation, by = "policy_id", sort = FALSE)
  if (nrow(merged) != nrow(admin) || nrow(merged) != nrow(valuation)) {
    stop("Merge lost rows: source tables do not share identical policy ids.")
  }
  merged[order(merged$policy_id), ]
}

#' Random train/test split with a fixed training size.
#'
#' @param df Merged policy data.
#' @param train_n Number of training rows (7,000 in the original design).
#' @param seed Random seed.
split_train_test <- function(df, train_n = 7000, seed = 20261214) {
  set.seed(seed)
  idx <- sample.int(nrow(df), size = train_n)
  list(train = df[idx, ], test = df[-idx, ])
}

#' Fit preprocessing statistics on the training set.
#'
#' @param train Training data frame.
#' @param predictors Candidate predictor names (23 source variables).
#' @param winsor_prob Tail probability winsorized in each tail of the
#'   error-prone recorded fields (default 0.005, i.e. limits at the 0.5th
#'   and 99.5th training percentiles). Use 0 (or `NA`) for no winsorization.
#'   Exposed so the sensitivity analysis can vary the threshold while every
#'   other preprocessing step is held fixed.
#' @param impute Numeric imputation strategy: `"median"` (default),
#'   `"mean"`, or `"median_indicator"` (median imputation plus a 0/1
#'   missingness-indicator column for each numeric variable that had any
#'   missing values in the training data). Factor variables are always
#'   mode-imputed.
#' @return A preprocessor object for [transform_preprocessor()].
fit_preprocessor <- function(train, predictors, winsor_prob = 0.005,
                             impute = c("median", "mean",
                                        "median_indicator")) {
  impute <- match.arg(impute)
  if (length(winsor_prob) != 1 || (!is.na(winsor_prob) &&
      (winsor_prob < 0 || winsor_prob >= 0.5))) {
    stop("winsor_prob must be a single value in [0, 0.5) or NA.")
  }
  numeric_vars <- predictors[vapply(train[predictors], is.numeric,
                                    logical(1))]
  factor_vars <- setdiff(predictors, numeric_vars)

  medians <- vapply(train[numeric_vars],
                    function(x) median(x, na.rm = TRUE), numeric(1))
  means <- vapply(train[numeric_vars],
                  function(x) mean(x, na.rm = TRUE), numeric(1))
  # Indicator columns are only created for variables actually observed to
  # be missing in training; a constant-zero indicator would be aliased.
  indicator_vars <- if (impute == "median_indicator") {
    numeric_vars[vapply(train[numeric_vars],
                        function(x) anyNA(x), logical(1))]
  } else {
    character(0)
  }
  # Winsorization is restricted to error-prone recorded fields; genuine
  # heavy-tailed quantities such as account value are left untouched so
  # tail policies remain predictable.
  winsor_vars <- intersect(c("premium_annual", "prior_withdrawals"),
                           numeric_vars)
  winsor_limits <- if (is.na(winsor_prob) || winsor_prob == 0) {
    list()
  } else {
    lapply(train[winsor_vars], function(x) {
      quantile(x, probs = c(winsor_prob, 1 - winsor_prob),
               na.rm = TRUE, names = FALSE)
    })
  }
  modes <- vapply(train[factor_vars], function(x) {
    tab <- table(x)
    names(tab)[which.max(tab)]
  }, character(1))
  factor_levels <- lapply(train[factor_vars], function(x) levels(factor(x)))

  prep <- list(predictors = predictors, numeric_vars = numeric_vars,
               factor_vars = factor_vars, medians = medians, means = means,
               impute = impute, indicator_vars = indicator_vars,
               winsor_prob = winsor_prob,
               winsor_limits = winsor_limits, modes = modes,
               factor_levels = factor_levels)
  # Record the design-matrix columns implied by the training data so the
  # test set can be aligned exactly.
  prep$design_columns <- colnames(.design_matrix(prep, train))
  prep
}

# Internal: impute, winsorise, engineer features and dummy-encode.
.design_matrix <- function(prep, df) {
  out <- df[, prep$predictors, drop = FALSE]
  # Missingness indicators must be recorded before imputation overwrites NA.
  indicators <- list()
  for (v in prep$indicator_vars) {
    indicators[[paste0(v, "_missing")]] <- as.numeric(is.na(out[[v]]))
  }
  fill_values <- if (identical(prep$impute, "mean")) prep$means else prep$medians
  for (v in prep$numeric_vars) {
    x <- out[[v]]
    x[is.na(x)] <- fill_values[[v]]
    if (v %in% names(prep$winsor_limits)) {
      lim <- prep$winsor_limits[[v]]
      x <- pmin(pmax(x, lim[1]), lim[2])
    }
    out[[v]] <- x
  }
  for (nm in names(indicators)) out[[nm]] <- indicators[[nm]]
  for (v in prep$factor_vars) {
    x <- as.character(out[[v]])
    x[is.na(x)] <- prep$modes[[v]]
    out[[v]] <- factor(x, levels = prep$factor_levels[[v]])
  }
  # Engineered terms capturing known valuation nonlinearities. These are
  # additional candidate terms derived from the 23 source predictors.
  out$log_account_value <- log1p(out$account_value)
  out$log_premium <- log1p(out$premium_annual)
  out$age_x_duration <- (out$age - 62) * out$policy_duration_years / 10
  out$account_x_guaranteed <- out$account_value *
    (out$guaranteed_rate - 0.02) / 1000

  mm <- model.matrix(~ . - 1, data = out)
  # Drop one dummy per factor to avoid the dummy-variable trap, keeping the
  # first level as reference (model.matrix with -1 keeps all levels).
  drop_cols <- character(0)
  for (v in prep$factor_vars) {
    lv <- prep$factor_levels[[v]]
    if (length(lv) > 1) drop_cols <- c(drop_cols, paste0(v, lv[1]))
  }
  mm[, setdiff(colnames(mm), drop_cols), drop = FALSE]
}

#' Apply a fitted preprocessor, returning a numeric design matrix aligned
#' to the training columns.
transform_preprocessor <- function(prep, df) {
  mm <- .design_matrix(prep, df)
  missing_cols <- setdiff(prep$design_columns, colnames(mm))
  for (col in missing_cols) {
    mm <- cbind(mm, matrix(0, nrow = nrow(mm), ncol = 1,
                           dimnames = list(NULL, col)))
  }
  mm[, prep$design_columns, drop = FALSE]
}

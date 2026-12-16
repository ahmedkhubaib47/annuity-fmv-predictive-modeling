#' Split-conformal prediction intervals
#'
#' Distribution-free prediction intervals with finite-sample marginal
#' coverage guarantees under exchangeability (Vovk et al.; Lei et al.
#' 2018, "Distribution-Free Predictive Inference for Regression").
#' The training data are split into a proper-training set (used to fit
#' the point model) and a calibration set (used only to compute absolute
#' residuals). For target miscoverage `alpha`, the interval half-width is
#' the `ceil((n_cal + 1) * (1 - alpha)) / n_cal` empirical quantile of
#' calibration absolute residuals; the resulting interval covers a new
#' exchangeable response with probability at least `1 - alpha`.
#'
#' The intervals here are constant-width (absolute-residual scores).
#' Because annuity FMV noise is heteroskedastic, marginal coverage can
#' coexist with under-coverage for large policies and over-coverage for
#' small ones; [conformal_coverage_by_group()] reports that breakdown
#' rather than hiding it.

#' Conformal quantile of calibration absolute residuals.
#'
#' @param calibration_residuals Residuals (actual - predicted) on the
#'   calibration set, from a model that did not train on those rows.
#' @param alpha Target miscoverage (e.g. 0.05 for a 95% interval).
#' @return Scalar half-width `q` such that `prediction +/- q` is the
#'   split-conformal interval.
conformal_quantile <- function(calibration_residuals, alpha = 0.05) {
  stopifnot(length(calibration_residuals) >= 10,
            alpha > 0, alpha < 1, all(is.finite(calibration_residuals)))
  scores <- sort(abs(calibration_residuals))
  n <- length(scores)
  rank <- min(ceiling((n + 1) * (1 - alpha)), n)
  scores[rank]
}

#' Split-conformal intervals around point predictions.
#'
#' @param predicted Point predictions for new observations.
#' @param calibration_residuals See [conformal_quantile()].
#' @param alpha Target miscoverage.
#' @return Data frame with `prediction`, `lower`, `upper`, `half_width`.
conformal_interval <- function(predicted, calibration_residuals,
                               alpha = 0.05) {
  q <- conformal_quantile(calibration_residuals, alpha = alpha)
  data.frame(prediction = predicted, lower = predicted - q,
             upper = predicted + q, half_width = q)
}

#' Empirical coverage and mean width of prediction intervals.
#'
#' @param actual Observed responses.
#' @param intervals Data frame from [conformal_interval()].
#' @return Named vector: coverage, mean_width, median_width, n.
interval_coverage <- function(actual, intervals) {
  stopifnot(length(actual) == nrow(intervals))
  c(coverage = mean(actual >= intervals$lower &
                      actual <= intervals$upper),
    mean_width = mean(intervals$upper - intervals$lower),
    median_width = stats::median(intervals$upper - intervals$lower),
    n = length(actual))
}

#' Coverage broken down by predicted-value group.
#'
#' Constant-width intervals under heteroskedastic noise are expected to
#' over-cover small policies and under-cover large ones; this diagnostic
#' makes the conditional-coverage gap explicit.
#'
#' @param actual Observed responses.
#' @param intervals Data frame from [conformal_interval()].
#' @param groups Number of equal-frequency groups by predicted value.
#' @return Data frame with one row per group (quartile by default):
#'   prediction range, n, coverage, mean width.
conformal_coverage_by_group <- function(actual, intervals, groups = 4) {
  breaks <- unique(stats::quantile(
    intervals$prediction,
    probs = seq(0, 1, length.out = groups + 1), names = FALSE))
  grp <- if (length(breaks) < 2) {
    rep(1L, length(actual))  # constant predictions: a single group
  } else {
    cut(intervals$prediction, breaks = breaks,
        include.lowest = TRUE, labels = FALSE)
  }
  rows <- lapply(sort(unique(grp)), function(g) {
    idx <- grp == g
    cov <- interval_coverage(actual[idx], intervals[idx, ])
    data.frame(group = g,
               prediction_min = min(intervals$prediction[idx]),
               prediction_max = max(intervals$prediction[idx]),
               n = sum(idx), coverage = cov[["coverage"]],
               mean_width = cov[["mean_width"]])
  })
  do.call(rbind, rows)
}

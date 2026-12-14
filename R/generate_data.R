#' Synthetic annuity policy data generation
#'
#' The original policy dataset is restricted and cannot be published. This
#' generator creates a clearly labelled synthetic substitute with the same
#' broad structure: 10,000 policies and 23 candidate predictors split across
#' two source tables (policy administration and valuation), so that the
#' merging and preprocessing steps of the original workflow are preserved.
#'
#' Data-generating process (documented for reproducibility):
#' \itemize{
#'   \item Demographics: age ~ truncated Normal(62, 11) on [35, 90];
#'     income and credit bands are ordinal and correlated with age.
#'   \item Product mix: fixed, indexed and variable annuities with different
#'     guaranteed-rate and expense-ratio distributions.
#'   \item Account value accumulates from annual premium over policy duration
#'     with product-dependent credited returns and withdrawal drag.
#'   \item Fair market value is a nonlinear function of account value,
#'     duration, guaranteed rate, rider holdings, surrender charges, health
#'     and smoking status, equity allocation (quadratic), and interactions,
#'     plus heteroskedastic noise proportional to account value. The noise
#'     represents unobserved valuation assumptions (discount curves,
#'     mortality tables, policyholder behaviour) in the original FMV figures.
#'   \item A small proportion of missing values and premium outliers is
#'     injected so preprocessing is genuinely exercised.
#' }
#'
#' @param n Number of policies.
#' @param seed Random seed.
#' @return A list with `admin` and `valuation` data frames keyed by
#'   `policy_id`. Together they contain 23 candidate predictors and the
#'   response `fair_market_value` (in the valuation table).
generate_policy_tables <- function(n = 10000, seed = 20261214) {
  set.seed(seed)

  policy_id <- sprintf("POL%06d", seq_len(n))

  ## ---- Demographics -------------------------------------------------------
  age <- pmin(pmax(round(rnorm(n, mean = 62, sd = 11)), 35), 90)
  gender <- factor(sample(c("Female", "Male"), n, replace = TRUE,
                          prob = c(0.52, 0.48)))
  marital_status <- factor(sample(
    c("Single", "Married", "Divorced", "Widowed"), n, replace = TRUE,
    prob = c(0.24, 0.58, 0.11, 0.07)))
  smoker <- rbinom(n, 1, 0.14)
  health_class <- factor(
    ifelse(smoker == 1,
           sample(c("Standard", "Substandard"), n, replace = TRUE,
                  prob = c(0.55, 0.45)),
           sample(c("Preferred", "Standard", "Substandard"), n,
                  replace = TRUE, prob = c(0.38, 0.47, 0.15))),
    levels = c("Preferred", "Standard", "Substandard"))

  # Ordinal bands driven by a latent affluence score correlated with age.
  affluence <- 0.35 * scale(age)[, 1] + rnorm(n)
  income_band <- cut(affluence, breaks = c(-Inf, -0.9, -0.25, 0.35, 1.0, Inf),
                     labels = c("<50k", "50-100k", "100-150k", "150-250k",
                                "250k+"))
  credit_band <- cut(affluence + rnorm(n, sd = 0.7),
                     breaks = c(-Inf, -1.1, -0.3, 0.5, Inf),
                     labels = c("Subprime", "Near-prime", "Prime",
                                "Super-prime"))
  state_region <- factor(sample(c("Northeast", "Midwest", "South", "West"),
                                n, replace = TRUE,
                                prob = c(0.21, 0.24, 0.36, 0.19)))
  distribution_channel <- factor(sample(
    c("Agent", "Broker", "Bank", "Direct"), n, replace = TRUE,
    prob = c(0.44, 0.27, 0.18, 0.11)))

  ## ---- Product ------------------------------------------------------------
  product_type <- factor(sample(c("Fixed", "Indexed", "Variable"), n,
                                replace = TRUE, prob = c(0.42, 0.31, 0.27)))
  payment_frequency <- factor(sample(c("Annual", "Semiannual", "Monthly"),
                                     n, replace = TRUE,
                                     prob = c(0.46, 0.17, 0.37)))

  admin <- data.frame(
    policy_id = policy_id, age = age, gender = gender,
    marital_status = marital_status, health_class = health_class,
    smoker = smoker, income_band = income_band, credit_band = credit_band,
    state_region = state_region, distribution_channel = distribution_channel,
    product_type = product_type, payment_frequency = payment_frequency,
    stringsAsFactors = FALSE
  )

  ## ---- Financial / valuation fields --------------------------------------
  income_mid <- c("<50k" = 38000, "50-100k" = 72000, "100-150k" = 122000,
                  "150-250k" = 192000, "250k+" = 340000)[as.character(income_band)]
  premium_annual <- round(exp(rnorm(
    n, mean = log(0.085 * income_mid), sd = 0.55)))

  policy_duration_years <- pmin(
    round(rgamma(n, shape = 2.2, scale = 3.4), 1),
    pmax(age - 30, 1))
  guaranteed_rate <- ifelse(
    product_type == "Fixed", rnorm(n, 0.031, 0.006),
    ifelse(product_type == "Indexed", rnorm(n, 0.016, 0.005),
           rnorm(n, 0.008, 0.004)))
  guaranteed_rate <- pmax(guaranteed_rate, 0)
  expense_ratio <- pmax(ifelse(
    product_type == "Variable", rnorm(n, 0.0115, 0.0028),
    ifelse(product_type == "Indexed", rnorm(n, 0.0075, 0.0020),
           rnorm(n, 0.0045, 0.0015))), 0.001)
  equity_allocation_pct <- ifelse(
    product_type == "Variable", rbeta(n, 5, 2.4),
    ifelse(product_type == "Indexed", rbeta(n, 2.2, 4.5),
           rbeta(n, 1.2, 9)))

  credited_return <- guaranteed_rate +
    equity_allocation_pct * rnorm(n, mean = 0.045, sd = 0.05) -
    expense_ratio
  withdrawal_rate <- ifelse(runif(n) < 0.42, 0,
                            rbeta(n, 1.6, 14))
  prior_withdrawals <- rpois(n, lambda = 2.2 * withdrawal_rate *
                               policy_duration_years * 4)
  account_value <- premium_annual *
    ((1 + credited_return)^policy_duration_years - 1) /
    pmax(credited_return, 0.004) * 0.16 +
    premium_annual * exp(rnorm(n, mean = 0.9, sd = 0.65))
  account_value <- pmax(account_value * (1 - 0.55 * withdrawal_rate), 1200)

  surrender_charge_pct <- pmax(
    0.09 * exp(-0.24 * policy_duration_years) + rnorm(n, sd = 0.004), 0)

  rider_income <- rbinom(n, 1, plogis(-0.7 + 0.025 * (age - 60) +
                                        0.5 * (product_type == "Indexed")))
  rider_death_benefit <- rbinom(n, 1, plogis(
    -0.4 + 0.6 * (marital_status == "Married") +
      0.4 * (product_type == "Variable")))
  rider_ltc <- rbinom(n, 1, plogis(-1.7 + 0.035 * (age - 60) +
                                     0.4 * (gender == "Female")))

  ## ---- Fair market value --------------------------------------------------
  valuation_factor <-
    0.86 +
    0.011 * policy_duration_years +
    2.4 * (guaranteed_rate - 0.02) -
    1.15 * surrender_charge_pct -
    2.6 * expense_ratio +
    0.10 * equity_allocation_pct -
    0.16 * equity_allocation_pct^2 +
    0.045 * rider_income +
    0.035 * rider_death_benefit +
    0.055 * rider_ltc -
    0.05 * smoker -
    0.04 * (health_class == "Substandard") +
    0.02 * (health_class == "Preferred") -
    0.55 * withdrawal_rate +
    0.0009 * (age - 62) * policy_duration_years +
    0.05 * sin(age / 9)
  rider_value <- premium_annual * (1.9 * rider_income +
                                     1.3 * rider_death_benefit +
                                     2.6 * rider_ltc)
  fmv_mean <- account_value * valuation_factor + rider_value
  fair_market_value <- pmax(
    fmv_mean + rnorm(n, sd = 0.21 * account_value + 3500), 500)

  valuation <- data.frame(
    policy_id = policy_id,
    premium_annual = premium_annual,
    account_value = round(account_value, 2),
    surrender_charge_pct = round(surrender_charge_pct, 4),
    policy_duration_years = policy_duration_years,
    guaranteed_rate = round(guaranteed_rate, 4),
    rider_income = rider_income,
    rider_death_benefit = rider_death_benefit,
    rider_ltc = rider_ltc,
    prior_withdrawals = prior_withdrawals,
    withdrawal_rate = round(withdrawal_rate, 4),
    equity_allocation_pct = round(equity_allocation_pct, 4),
    expense_ratio = round(expense_ratio, 4),
    fair_market_value = round(fair_market_value, 2),
    stringsAsFactors = FALSE
  )

  ## ---- Injected recording errors / missingness ---------------------------
  # Premium recording outliers are injected into the recorded field only,
  # after account value and FMV are computed, mimicking data-entry errors
  # that preprocessing (winsorisation) is expected to neutralise.
  outlier_idx <- sample.int(n, size = round(0.004 * n))
  valuation$premium_annual[outlier_idx] <-
    valuation$premium_annual[outlier_idx] *
    sample(c(8, 12, 20), length(outlier_idx), replace = TRUE)
  admin$income_band[sample.int(n, round(0.015 * n))] <- NA
  admin$credit_band[sample.int(n, round(0.010 * n))] <- NA
  valuation$withdrawal_rate[sample.int(n, round(0.008 * n))] <- NA

  list(admin = admin, valuation = valuation)
}

#' Names of the 23 candidate predictors (excludes id and response).
predictor_names <- function() {
  c("age", "gender", "marital_status", "health_class", "smoker",
    "income_band", "credit_band", "state_region", "distribution_channel",
    "product_type", "payment_frequency",
    "premium_annual", "account_value", "surrender_charge_pct",
    "policy_duration_years", "guaranteed_rate", "rider_income",
    "rider_death_benefit", "rider_ltc", "prior_withdrawals",
    "withdrawal_rate", "equity_allocation_pct", "expense_ratio")
}

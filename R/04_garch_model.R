# ----------------------------------------------------------------------------
# 04_garch_model.R
#
# Purpose:
#   Estimate one sGARCH(1,1) model per asset with Student-t innovations
#   (rugarch::ugarchspec(distribution.model = "std")). The fitted models
#   produce, for each asset and date:
#     - conditional mean       (mu_t)
#     - conditional volatility (sigma_t)
#     - raw residual           (epsilon_t = r_t - mu_t)
#     - standardised residual  (z_t = epsilon_t / sigma_t)
#     - standardised loss      (-z_t, so positive values denote downside)
#
#   These outputs are the inputs to the EVT / GARCH-EVT VaR-ES stages that
#   follow in scripts 05-07.
#
# Expected inputs (whichever exists first; RDS preferred):
#   - data/processed/returns_daily.rds
#   - data/processed/returns_daily.csv
#   with columns: date, symbol, asset, adjusted, log_return, loss.
#
# Expected outputs:
#   Tidy GARCH series (one row per asset x date):
#     - data/processed/garch_outputs.{csv,rds}
#   Tables:
#     - outputs/tables/garch_parameter_estimates.{csv,rds}
#     - outputs/tables/garch_model_summary.{csv,rds}
#     - outputs/tables/garch_model_failures.{csv,rds}   (empty if no failures)
#   Figures (PNG, under outputs/figures/):
#     - garch_conditional_volatility.png
#     - garch_standardised_residuals.png
#     - garch_standardised_residual_density.png
#     - garch_standardised_residual_qq.png
#
# Notes:
#   - One model per asset; assets are fit independently with tryCatch so a
#     single failure does not abort the run.
#   - Reportable parameter standard errors are taken from rugarch's robust
#     (sandwich) covariance estimate when available, else the standard one.
#   - Run from the project root (e.g. `Rscript R/04_garch_model.R`).
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(janitor)
  library(rugarch)
  library(ggplot2)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

ensure_dir(c(
  "data/processed",
  "outputs/tables",
  "outputs/figures"
))

# Read input ----------------------------------------------------------------
input <- safe_read_rds_or_csv(
  rds_path = "data/processed/returns_daily.rds",
  csv_path = "data/processed/returns_daily.csv"
)
returns_raw <- input$data
input_path  <- input$path

message("Read ", nrow(returns_raw), " return rows from: ", input_path)

required_cols <- c("date", "symbol", "asset", "adjusted", "log_return", "loss")
check_required_columns(returns_raw, required_cols)

# Coerce + clean ------------------------------------------------------------
returns_typed <- returns_raw |>
  dplyr::mutate(
    date       = as.Date(date),
    log_return = suppressWarnings(as.numeric(log_return)),
    loss       = suppressWarnings(as.numeric(loss))
  )

non_finite_count <- sum(
  !is.finite(returns_typed$log_return) | !is.finite(returns_typed$loss)
)
if (non_finite_count > 0) {
  warning(
    "Removing ", non_finite_count,
    " row(s) with missing or non-finite log_return / loss.",
    call. = FALSE
  )
}

returns <- returns_typed |>
  dplyr::filter(is.finite(log_return), is.finite(loss)) |>
  dplyr::arrange(symbol, date)

if (nrow(returns) == 0) {
  stop("No valid return observations remain after cleaning.", call. = FALSE)
}

# Duplicate check
dup_rows <- returns |>
  dplyr::count(date, symbol) |>
  dplyr::filter(n > 1)
if (nrow(dup_rows) > 0) {
  warning(
    "Found ", nrow(dup_rows),
    " duplicated date-symbol row(s) in returns input.",
    call. = FALSE
  )
}

# Per-asset obs counts
obs_counts <- returns |>
  dplyr::count(symbol, name = "n_obs") |>
  dplyr::arrange(symbol)

low_obs <- dplyr::filter(obs_counts, n_obs < 1000)
if (nrow(low_obs) > 0) {
  for (j in seq_len(nrow(low_obs))) {
    warning(
      "Symbol '", low_obs$symbol[j], "' has only ", low_obs$n_obs[j],
      " valid returns (< 1000); GARCH estimates may be unstable.",
      call. = FALSE
    )
  }
}

# GARCH specification -------------------------------------------------------
garch_spec <- rugarch::ugarchspec(
  variance.model = list(
    model      = "sGARCH",
    garchOrder = c(1, 1)
  ),
  mean.model = list(
    armaOrder    = c(0, 0),
    include.mean = TRUE
  ),
  distribution.model = "std"
)

model_label_short <- "sGARCH(1,1)"
distribution_used <- "std"

message(
  "GARCH spec       : ", model_label_short,
  " with ", distribution_used, " innovations, mean.model = ARMA(0,0)+mu"
)

# Fit one model per asset ---------------------------------------------------
asset_meta <- returns |>
  dplyr::distinct(symbol, asset) |>
  dplyr::arrange(symbol)

fits     <- list()
failures <- tibble::tibble(
  symbol = character(0),
  asset  = character(0),
  error_message = character(0)
)

for (i in seq_len(nrow(asset_meta))) {
  sym <- asset_meta$symbol[i]
  ast <- asset_meta$asset[i]

  asset_returns <- returns |>
    dplyr::filter(symbol == sym) |>
    dplyr::arrange(date)

  message("Fitting ", model_label_short, "-", distribution_used,
          " for ", sym, " (", ast, ")  n=", nrow(asset_returns))

  res <- safe_garch_fit(
    returns = asset_returns$log_return,
    spec    = garch_spec,
    solver  = "hybrid"
  )

  if (!is.null(res$error)) {
    message("  FAILED: ", res$error)
    failures <- dplyr::bind_rows(
      failures,
      tibble::tibble(symbol = sym, asset = ast, error_message = res$error)
    )
    next
  }

  fits[[sym]] <- list(
    symbol = sym,
    asset  = ast,
    fit    = res$fit,
    data   = asset_returns
  )
}

successful_symbols <- names(fits)

if (length(successful_symbols) == 0) {
  # Persist the failures table even in the hard-stop branch so the user has
  # a record of what went wrong.
  write_csv_and_rds(failures, "outputs/tables/garch_model_failures")
  stop("No GARCH models were successfully fitted.", call. = FALSE)
}

# Warn on non-zero convergence status
convergence_issues <- character(0)
for (s in successful_symbols) {
  conv <- rugarch::convergence(fits[[s]]$fit)
  if (!is.numeric(conv) || is.na(conv) || conv != 0) {
    convergence_issues <- c(convergence_issues, s)
    warning(
      "Non-zero convergence status (", conv, ") for ", s,
      "; parameter estimates and inference may be unreliable.",
      call. = FALSE
    )
  }
}

# Persist failure table (always)
failure_paths <- write_csv_and_rds(
  failures,
  base_path = "outputs/tables/garch_model_failures"
)

# Build tidy per-(asset,date) outputs ---------------------------------------
extract_series <- function(item) {
  fit <- item$fit
  d   <- item$data
  std_resid <- as.numeric(rugarch::residuals(fit, standardize = TRUE))
  tibble::tibble(
    date                   = d$date,
    symbol                 = item$symbol,
    asset                  = item$asset,
    log_return             = d$log_return,
    loss                   = d$loss,
    conditional_mean       = as.numeric(rugarch::fitted(fit)),
    conditional_volatility = as.numeric(rugarch::sigma(fit)),
    residual               = as.numeric(rugarch::residuals(fit, standardize = FALSE)),
    standardised_residual  = std_resid,
    std_resid_loss         = -std_resid
  )
}

garch_outputs <- purrr::map_dfr(fits, extract_series) |>
  dplyr::arrange(symbol, date)

# Validate GARCH outputs
if (nrow(garch_outputs) == 0) {
  stop("GARCH outputs dataset is empty.", call. = FALSE)
}
if (any(!is.finite(garch_outputs$conditional_volatility)) ||
    any(garch_outputs$conditional_volatility <= 0)) {
  stop(
    "Conditional volatility contains missing, non-finite, or non-positive ",
    "values for at least one fitted asset.",
    call. = FALSE
  )
}
if (any(!is.finite(garch_outputs$standardised_residual))) {
  stop(
    "Standardised residuals contain missing or non-finite values for at ",
    "least one fitted asset.",
    call. = FALSE
  )
}

outputs_paths <- write_csv_and_rds(
  garch_outputs,
  base_path = "data/processed/garch_outputs"
)

# Parameter table -----------------------------------------------------------
# rugarch stores standard and robust coefficient matrices in @fit$matcoef and
# @fit$robust.matcoef respectively, both as 4-column matrices ordered
# Estimate, Std. Error, t value, Pr(>|t|). We prefer the robust matrix when
# present and non-empty.
extract_param_table <- function(item) {
  fit <- item$fit
  matcoef <- tryCatch(fit@fit$robust.matcoef, error = function(e) NULL)
  if (is.null(matcoef) || nrow(matcoef) == 0) {
    matcoef <- tryCatch(fit@fit$matcoef, error = function(e) NULL)
  }
  if (is.null(matcoef) || nrow(matcoef) == 0) {
    # Fall back to coef() so we at least report point estimates.
    co <- rugarch::coef(fit)
    return(tibble::tibble(
      symbol                = item$symbol,
      asset                 = item$asset,
      parameter             = names(co),
      estimate              = as.numeric(co),
      robust_standard_error = NA_real_,
      t_value               = NA_real_,
      p_value               = NA_real_,
      model                 = model_label_short,
      distribution          = distribution_used,
      n_obs                 = nrow(item$data),
      convergence_status    = rugarch::convergence(fit)
    ))
  }
  tibble::tibble(
    symbol                = item$symbol,
    asset                 = item$asset,
    parameter             = rownames(matcoef),
    estimate              = as.numeric(matcoef[, 1]),
    robust_standard_error = as.numeric(matcoef[, 2]),
    t_value               = as.numeric(matcoef[, 3]),
    p_value               = as.numeric(matcoef[, 4]),
    model                 = model_label_short,
    distribution          = distribution_used,
    n_obs                 = nrow(item$data),
    convergence_status    = rugarch::convergence(fit)
  )
}

param_tbl <- purrr::map_dfr(fits, extract_param_table) |>
  dplyr::arrange(symbol, parameter)

param_paths <- write_csv_and_rds(
  param_tbl,
  base_path = "outputs/tables/garch_parameter_estimates"
)

# Model summary table -------------------------------------------------------
classify_persistence <- function(ab_sum) {
  if (is.na(ab_sum))         return(NA_character_)
  if (ab_sum < 0.80)         return("Low persistence")
  if (ab_sum < 0.95)         return("Moderate persistence")
  if (ab_sum < 1.00)         return("High persistence")
  "Non-stationary or near-integrated"
}

extract_model_summary <- function(item) {
  fit <- item$fit
  d   <- item$data
  co  <- rugarch::coef(fit)

  omega  <- if ("omega"  %in% names(co)) as.numeric(co["omega"])  else NA_real_
  alpha1 <- if ("alpha1" %in% names(co)) as.numeric(co["alpha1"]) else NA_real_
  beta1  <- if ("beta1"  %in% names(co)) as.numeric(co["beta1"])  else NA_real_
  ab_sum <- alpha1 + beta1

  uncond_vol <- if (!is.na(omega) && !is.na(ab_sum) &&
                    omega > 0 && ab_sum < 1) {
    sqrt(omega / (1 - ab_sum))
  } else {
    NA_real_
  }

  ic <- tryCatch(rugarch::infocriteria(fit), error = function(e) NULL)
  aic_val <- if (!is.null(ic) && "Akaike" %in% rownames(ic)) ic["Akaike", 1] else NA_real_
  bic_val <- if (!is.null(ic) && "Bayes"  %in% rownames(ic)) ic["Bayes",  1] else NA_real_

  ll <- tryCatch(as.numeric(rugarch::likelihood(fit)), error = function(e) NA_real_)

  tibble::tibble(
    symbol                   = item$symbol,
    asset                    = item$asset,
    model                    = model_label_short,
    distribution             = distribution_used,
    n_obs                    = nrow(d),
    start_date               = min(d$date),
    end_date                 = max(d$date),
    convergence_status       = rugarch::convergence(fit),
    log_likelihood           = ll,
    aic                      = as.numeric(aic_val),
    bic                      = as.numeric(bic_val),
    omega                    = omega,
    alpha1                   = alpha1,
    beta1                    = beta1,
    alpha1_plus_beta1        = ab_sum,
    persistence_comment      = classify_persistence(ab_sum),
    unconditional_volatility = uncond_vol
  )
}

model_summary <- purrr::map_dfr(fits, extract_model_summary) |>
  dplyr::arrange(symbol)

summary_paths <- write_csv_and_rds(
  model_summary,
  base_path = "outputs/tables/garch_model_summary"
)

# Warn on near-integrated persistence (alpha1 + beta1 >= 1).
near_int <- dplyr::filter(model_summary,
                          !is.na(alpha1_plus_beta1) & alpha1_plus_beta1 >= 1)
if (nrow(near_int) > 0) {
  for (j in seq_len(nrow(near_int))) {
    warning(
      "alpha1 + beta1 >= 1 for '", near_int$symbol[j],
      "' (= ", round(near_int$alpha1_plus_beta1[j], 4),
      "); GARCH process appears non-stationary / near-integrated.",
      call. = FALSE
    )
  }
}

# Figures -------------------------------------------------------------------
base_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold"),
    strip.text       = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  )

# (a) Conditional volatility
p_vol <- ggplot2::ggplot(
  garch_outputs,
  ggplot2::aes(x = date, y = conditional_volatility)
) +
  ggplot2::geom_line(colour = "darkorange", linewidth = 0.4) +
  ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = "Date",
    y = expression(sigma[t]),
    title = "GARCH(1,1)-std conditional volatility"
  ) +
  base_theme

save_plot_png(
  p_vol,
  "outputs/figures/garch_conditional_volatility.png",
  width = 10, height = 7
)

# (b) Standardised residuals through time
p_resid <- ggplot2::ggplot(
  garch_outputs,
  ggplot2::aes(x = date, y = standardised_residual)
) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
  ggplot2::geom_line(linewidth = 0.3, colour = "steelblue") +
  ggplot2::facet_wrap(~ asset, ncol = 1) +
  ggplot2::labs(
    x = "Date",
    y = expression(z[t]),
    title = "GARCH(1,1)-std standardised residuals"
  ) +
  base_theme

save_plot_png(
  p_resid,
  "outputs/figures/garch_standardised_residuals.png",
  width = 10, height = 7
)

# (c) Density of standardised residuals vs Normal(0, 1)
p_density <- ggplot2::ggplot(
  garch_outputs,
  ggplot2::aes(x = standardised_residual)
) +
  ggplot2::geom_density(fill = "steelblue", alpha = 0.35, colour = NA) +
  ggplot2::stat_function(
    fun    = stats::dnorm,
    args   = list(mean = 0, sd = 1),
    colour = "firebrick",
    linewidth = 0.7
  ) +
  ggplot2::facet_wrap(~ asset, scales = "free") +
  ggplot2::labs(
    x = expression(z[t]),
    y = "Density",
    title = "Standardised residual density vs. N(0, 1)",
    subtitle = "Blue: empirical kernel density; red: standard normal"
  ) +
  base_theme

save_plot_png(
  p_density,
  "outputs/figures/garch_standardised_residual_density.png",
  width = 11, height = 5
)

# (d) Normal Q-Q of standardised residuals
p_qq <- ggplot2::ggplot(
  garch_outputs,
  ggplot2::aes(sample = standardised_residual)
) +
  ggplot2::stat_qq(size = 0.6, alpha = 0.5, colour = "steelblue") +
  ggplot2::stat_qq_line(colour = "firebrick") +
  ggplot2::facet_wrap(~ asset, scales = "free") +
  ggplot2::labs(
    x = "Theoretical Normal quantiles",
    y = "Sample quantiles",
    title = "Normal Q-Q plot of GARCH standardised residuals"
  ) +
  base_theme

save_plot_png(
  p_qq,
  "outputs/figures/garch_standardised_residual_qq.png",
  width = 11, height = 5
)

# Console summary -----------------------------------------------------------
table_paths <- c(
  outputs_paths$csv, outputs_paths$rds,
  param_paths$csv,   param_paths$rds,
  summary_paths$csv, summary_paths$rds,
  failure_paths$csv, failure_paths$rds
)
figure_paths <- c(
  "outputs/figures/garch_conditional_volatility.png",
  "outputs/figures/garch_standardised_residuals.png",
  "outputs/figures/garch_standardised_residual_density.png",
  "outputs/figures/garch_standardised_residual_qq.png"
)

cat("\n--- GARCH Modelling Summary --------------------------------\n")
cat("Input file          : ", input_path, "\n", sep = "")
cat("Return rows read    : ", nrow(returns_raw), "\n", sep = "")
cat("Valid rows used     : ", nrow(returns), "\n", sep = "")
cat("Model spec          : ", model_label_short,
    " with ", distribution_used, " innovations\n", sep = "")
cat("Symbols fitted (",
    length(successful_symbols), "): ",
    paste(successful_symbols, collapse = ", "), "\n", sep = "")
cat("Symbols failed (",
    nrow(failures), "): ",
    if (nrow(failures) > 0) paste(failures$symbol, collapse = ", ") else "none",
    "\n", sep = "")

cat("\nTables / data files written:\n")
for (p in table_paths) cat("  - ", p, "\n", sep = "")

cat("\nFigures written:\n")
for (p in figure_paths) cat("  - ", p, "\n", sep = "")

cat("\nModel summary (one row per asset):\n")
print(model_summary |>
        dplyr::select(symbol, n_obs,
                      omega, alpha1, beta1,
                      alpha1_plus_beta1,
                      persistence_comment,
                      unconditional_volatility,
                      log_likelihood, aic, bic))

warning_msgs <- character(0)
if (non_finite_count > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0(non_finite_count, " non-finite log_return / loss row(s) removed.")
  )
}
if (nrow(dup_rows) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0(nrow(dup_rows),
           " duplicated date-symbol row(s) detected in input.")
  )
}
if (nrow(low_obs) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Assets with <1000 returns: ",
           paste(low_obs$symbol, collapse = ", "), ".")
  )
}
if (length(convergence_issues) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Non-zero convergence status for: ",
           paste(convergence_issues, collapse = ", "), ".")
  )
}
if (nrow(near_int) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("alpha1+beta1 >= 1 for: ",
           paste(near_int$symbol, collapse = ", "), ".")
  )
}
if (nrow(failures) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0(nrow(failures), " asset(s) failed to fit; see failure table.")
  )
}
if (length(warning_msgs) > 0) {
  cat("\nWarnings:\n")
  for (m in warning_msgs) cat("  - ", m, "\n", sep = "")
} else {
  cat("\nNo warnings.\n")
}
cat("------------------------------------------------------------\n")

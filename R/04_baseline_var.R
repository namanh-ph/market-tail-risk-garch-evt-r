# ----------------------------------------------------------------------------
# 04_baseline_var.R
#
# Purpose:
#   Estimate baseline one-day Value-at-Risk (VaR) for each asset under two
#   simple models, at 95% and 99% confidence levels:
#     - Historical VaR: empirical quantile of the loss distribution
#     - Normal VaR    : -(mu + sigma * qnorm(1 - alpha))
#
#   VaR is reported as a positive loss threshold (sign convention shared with
#   the EVT and GARCH-EVT stages downstream).
#
# Expected inputs (whichever exists first; RDS preferred):
#   - data/processed/returns_daily.rds
#   - data/processed/returns_daily.csv
#   with columns: date, symbol, asset, adjusted, log_return, loss.
#
# Expected outputs:
#   - outputs/tables/baseline_var_estimates.{csv,rds}   (long, one row per
#       asset x confidence_level x model)
#   - outputs/tables/baseline_var_comparison.{csv,rds}  (wide, one row per
#       asset x confidence_level, side-by-side historical vs normal)
#
# Notes:
#   - This script intentionally does not implement GARCH, EVT, Expected
#     Shortfall, GARCH-EVT VaR, or backtesting; those are later stages.
#   - Run from the project root (e.g. `Rscript R/04_baseline_var.R`).
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(janitor)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

ensure_dir("outputs/tables")

# Configuration -------------------------------------------------------------
confidence_levels <- c(0.95, 0.99)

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

# Coerce types and clean ----------------------------------------------------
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

# Per-asset observation counts
obs_counts <- returns |>
  dplyr::count(symbol, name = "n_obs") |>
  dplyr::arrange(symbol)

low_obs <- dplyr::filter(obs_counts, n_obs < 1000)
if (nrow(low_obs) > 0) {
  for (j in seq_len(nrow(low_obs))) {
    warning(
      "Symbol '", low_obs$symbol[j], "' has only ", low_obs$n_obs[j],
      " valid returns (< 1000); VaR estimates may be unstable.",
      call. = FALSE
    )
  }
}

# Per-asset summary stats ---------------------------------------------------
# Computed once per asset so the Normal VaR formula does not re-derive
# mean / sd for every confidence level.
asset_stats <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::summarise(
    n_obs       = dplyr::n(),
    start_date  = min(date),
    end_date    = max(date),
    mean_return = mean(log_return),
    sd_return   = stats::sd(log_return),
    .groups     = "drop"
  )

# Warn on degenerate sd (would make Normal VaR collapse to -mean).
zero_sd <- asset_stats |>
  dplyr::filter(is.na(sd_return) | sd_return == 0)
if (nrow(zero_sd) > 0) {
  for (j in seq_len(nrow(zero_sd))) {
    warning(
      "Sample standard deviation is zero or NA for '",
      zero_sd$symbol[j],
      "'; Normal VaR for that asset will reflect only the mean term.",
      call. = FALSE
    )
  }
}

# Loss vectors per asset (kept as a list-column so we can compute the
# empirical quantile at each confidence level inside the tidy grid below).
losses_by_asset <- returns |>
  dplyr::group_by(symbol) |>
  dplyr::summarise(losses = list(loss), .groups = "drop")

# Asset x confidence-level grid ---------------------------------------------
asset_cl_grid <- asset_stats |>
  tidyr::crossing(confidence_level = confidence_levels) |>
  dplyr::left_join(losses_by_asset, by = "symbol") |>
  dplyr::mutate(
    alpha = 1 - confidence_level,
    historical_var = purrr::map2_dbl(
      losses, confidence_level,
      function(loss_vec, cl) safe_quantile(loss_vec, probs = cl)
    ),
    # Lower-tail return quantile under Normal(mean_return, sd_return),
    # then converted to a positive loss threshold via the sign flip.
    normal_return_quantile = mean_return + sd_return * stats::qnorm(1 - confidence_level),
    normal_var = -normal_return_quantile
  ) |>
  dplyr::select(-losses, -normal_return_quantile)

# Long-form VaR table (one row per asset x confidence_level x model) -------
make_model_rows <- function(grid, model_label, var_col) {
  grid |>
    dplyr::mutate(
      model    = model_label,
      var_loss = .data[[var_col]]
    ) |>
    dplyr::select(
      symbol, asset, model,
      confidence_level, alpha,
      n_obs, start_date, end_date,
      mean_return, sd_return,
      var_loss
    )
}

baseline_var_long <- dplyr::bind_rows(
  make_model_rows(asset_cl_grid, "Historical VaR", "historical_var"),
  make_model_rows(asset_cl_grid, "Normal VaR",     "normal_var")
) |>
  dplyr::arrange(symbol, confidence_level, model)

# Wide comparison table (one row per asset x confidence_level) -------------
zero_hist <- asset_cl_grid |>
  dplyr::filter(!is.na(historical_var) & historical_var == 0)

if (nrow(zero_hist) > 0) {
  warning(
    "Historical VaR is zero for ", nrow(zero_hist),
    " asset x confidence-level combination(s); ",
    "normal_to_historical_ratio set to NA for those rows.",
    call. = FALSE
  )
}

baseline_var_wide <- asset_cl_grid |>
  dplyr::mutate(
    normal_minus_historical    = normal_var - historical_var,
    normal_to_historical_ratio = dplyr::if_else(
      !is.na(historical_var) & historical_var == 0,
      NA_real_,
      normal_var / historical_var
    )
  ) |>
  dplyr::select(
    symbol, asset, confidence_level,
    historical_var, normal_var,
    normal_minus_historical, normal_to_historical_ratio
  ) |>
  dplyr::arrange(symbol, confidence_level)

# Final validation ----------------------------------------------------------
if (nrow(baseline_var_long) == 0) {
  stop("Baseline VaR table is empty.", call. = FALSE)
}

if (any(is.na(baseline_var_long$var_loss))) {
  stop("Some VaR estimates are missing (NA).", call. = FALSE)
}

if (any(!is.finite(baseline_var_long$var_loss))) {
  stop("Some VaR estimates are non-finite.", call. = FALSE)
}

negative_var <- dplyr::filter(baseline_var_long, var_loss < 0)
if (nrow(negative_var) > 0) {
  warning(
    "Found ", nrow(negative_var),
    " negative VaR estimate(s); positive loss-threshold convention violated. ",
    "Inspect mean / sd / loss inputs for the affected asset(s).",
    call. = FALSE
  )
}

# Persist outputs -----------------------------------------------------------
long_paths <- write_csv_and_rds(
  baseline_var_long,
  base_path = "outputs/tables/baseline_var_estimates"
)

wide_paths <- write_csv_and_rds(
  baseline_var_wide,
  base_path = "outputs/tables/baseline_var_comparison"
)

# Console summary -----------------------------------------------------------
cat("\n--- Baseline VaR Summary -----------------------------------\n")
cat("Input file        : ", input_path, "\n", sep = "")
cat("Return rows read  : ", nrow(returns_raw), "\n", sep = "")
cat("Valid rows used   : ", nrow(returns), "\n", sep = "")
cat("Symbols processed : ",
    paste(sort(unique(returns$symbol)), collapse = ", "),
    "\n", sep = "")
cat("Confidence levels : ",
    paste(format(confidence_levels), collapse = ", "),
    "\n", sep = "")
cat("Tables written:\n")
cat("  - ", long_paths$csv, "\n", sep = "")
cat("  - ", long_paths$rds, "\n", sep = "")
cat("  - ", wide_paths$csv, "\n", sep = "")
cat("  - ", wide_paths$rds, "\n", sep = "")

cat("\nVaR estimates (positive loss thresholds):\n")
print(baseline_var_wide)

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
    paste0(nrow(dup_rows), " duplicated date-symbol row(s) detected in input.")
  )
}
if (nrow(low_obs) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Assets with <1000 returns: ",
           paste(low_obs$symbol, collapse = ", "), ".")
  )
}
if (nrow(zero_sd) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Zero / NA sd for: ",
           paste(zero_sd$symbol, collapse = ", "), ".")
  )
}
if (nrow(zero_hist) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Zero historical VaR for ", nrow(zero_hist), " row(s); ratio = NA.")
  )
}
if (nrow(negative_var) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0(nrow(negative_var), " negative VaR estimate(s).")
  )
}
if (length(warning_msgs) > 0) {
  cat("\nWarnings:\n")
  for (m in warning_msgs) cat("  - ", m, "\n", sep = "")
} else {
  cat("\nNo warnings.\n")
}
cat("------------------------------------------------------------\n")

# ----------------------------------------------------------------------------
# 08_generate_outputs.R
#
# Purpose:
#   Consolidation + audit layer. Reads every dataset produced by scripts
#   01-07, renders a fixed set of report-ready figures (12 x 8 in @ 300 dpi)
#   to outputs/figures/ and a fixed set of report-ready tables (CSV +
#   RDS, with consistent rounding rules) to outputs/tables/report_ready/,
#   then writes:
#     - outputs/tables/output_inventory.{csv,rds}
#     - outputs/tables/missing_outputs.{csv,rds}
#     - outputs/tables/report_ready/table_16_project_dashboard.{csv,rds}
#
#   This script does NOT refit any model or change any estimate. It
#   re-renders / re-shapes existing artefacts with a single visual style
#   and a consistent rounding policy so they are ready to drop into a
#   report.
#
# Run from the project root: `Rscript R/08_generate_outputs.R`.
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(janitor)
  library(ggplot2)
  library(gt)
  library(scales)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

# Output directories --------------------------------------------------------
output_dirs <- c(
  "outputs/figures",
  "outputs/tables",
  "outputs/tables/report_ready"
)
ensure_dir(output_dirs)

# Consistent project-wide ordering ------------------------------------------
SYMBOL_LEVELS <- c("^AXJO", "CBA.AX", "BHP.AX")
ASSET_LEVELS  <- c("ASX 200", "Commonwealth Bank", "BHP")
MODEL_LEVELS  <- c("Historical", "Normal", "GARCH", "GARCH-EVT")
CONF_LEVELS   <- c(0.95, 0.99)

apply_factor_order <- function(data) {
  if ("symbol" %in% names(data)) {
    data$symbol <- factor(data$symbol, levels = SYMBOL_LEVELS)
  }
  if ("asset" %in% names(data)) {
    data$asset <- factor(data$asset, levels = ASSET_LEVELS)
  }
  if ("model" %in% names(data)) {
    data$model <- factor(data$model, levels = MODEL_LEVELS)
  }
  if ("confidence_level" %in% names(data)) {
    data$confidence_label <- paste0(
      format(100 * data$confidence_level), "% conf."
    )
    data$confidence_label <- factor(
      data$confidence_label,
      levels = paste0(format(100 * CONF_LEVELS), "% conf.")
    )
  }
  data
}

# ---- Read inputs ----------------------------------------------------------
# Each input is read via safe_read_rds_or_csv where present, or marked
# missing. Core inputs hard-stop the script; optional inputs only warn.

read_optional <- function(rds_path, csv_path, label, required = FALSE) {
  exists_any <- file.exists(rds_path) || file.exists(csv_path)
  if (!exists_any) {
    if (required) {
      stop("Required input is missing: ", label,
           "\n  Looked for: ", rds_path, " and ", csv_path,
           call. = FALSE)
    }
    warning("Optional input missing: ", label, call. = FALSE)
    return(list(data = NULL, path = NA_character_, present = FALSE))
  }
  res <- safe_read_rds_or_csv(rds_path, csv_path)
  list(data = res$data, path = res$path, present = TRUE)
}

cat("Reading input datasets...\n")

prices_in       <- read_optional("data/raw/prices_adjusted_daily.rds",
                                 "data/raw/prices_adjusted_daily.csv",
                                 "adjusted price data", required = TRUE)
returns_in      <- read_optional("data/processed/returns_daily.rds",
                                 "data/processed/returns_daily.csv",
                                 "daily returns",       required = TRUE)
ret_summary_in  <- read_optional("outputs/tables/returns_summary.rds",
                                 "outputs/tables/returns_summary.csv",
                                 "returns summary")
tail_diag_in    <- read_optional("outputs/tables/tail_diagnostics.rds",
                                 "outputs/tables/tail_diagnostics.csv",
                                 "tail diagnostics",    required = TRUE)
extreme_loss_in <- read_optional("outputs/tables/extreme_loss_observations.rds",
                                 "outputs/tables/extreme_loss_observations.csv",
                                 "extreme loss observations")
roll_vol_in     <- read_optional("data/processed/rolling_volatility_60d.rds",
                                 "data/processed/rolling_volatility_60d.csv",
                                 "rolling volatility")
garch_out_in    <- read_optional("data/processed/garch_outputs.rds",
                                 "data/processed/garch_outputs.csv",
                                 "GARCH outputs",       required = TRUE)
garch_params_in <- read_optional("outputs/tables/garch_parameter_estimates.rds",
                                 "outputs/tables/garch_parameter_estimates.csv",
                                 "GARCH parameter estimates")
garch_summ_in   <- read_optional("outputs/tables/garch_model_summary.rds",
                                 "outputs/tables/garch_model_summary.csv",
                                 "GARCH model summary")
evt_params_in   <- read_optional("outputs/tables/evt_parameter_estimates.rds",
                                 "outputs/tables/evt_parameter_estimates.csv",
                                 "EVT parameter estimates", required = TRUE)
evt_thr_in      <- read_optional("outputs/tables/evt_threshold_diagnostics.rds",
                                 "outputs/tables/evt_threshold_diagnostics.csv",
                                 "EVT threshold diagnostics")
evt_tailq_in    <- read_optional("outputs/tables/evt_tail_quantile_diagnostics.rds",
                                 "outputs/tables/evt_tail_quantile_diagnostics.csv",
                                 "EVT tail quantile diagnostics")
var_es_long_in  <- read_optional("outputs/tables/var_es_estimates.rds",
                                 "outputs/tables/var_es_estimates.csv",
                                 "VaR / ES estimates",  required = TRUE)
var_es_wide_in  <- read_optional("outputs/tables/var_es_comparison.rds",
                                 "outputs/tables/var_es_comparison.csv",
                                 "VaR / ES comparison")
var_es_rank_in  <- read_optional("outputs/tables/var_es_model_ranking.rds",
                                 "outputs/tables/var_es_model_ranking.csv",
                                 "VaR / ES model ranking")
bt_series_in    <- read_optional("data/processed/var_backtest_series.rds",
                                 "data/processed/var_backtest_series.csv",
                                 "VaR backtest series", required = TRUE)
bt_summary_in   <- read_optional("outputs/tables/var_backtesting_summary.rds",
                                 "outputs/tables/var_backtesting_summary.csv",
                                 "VaR backtesting summary")
kupiec_in       <- read_optional("outputs/tables/kupiec_uc_test.rds",
                                 "outputs/tables/kupiec_uc_test.csv",
                                 "Kupiec UC test")
chris_in        <- read_optional("outputs/tables/christoffersen_independence_test.rds",
                                 "outputs/tables/christoffersen_independence_test.csv",
                                 "Christoffersen independence test")
bt_comparison_in <- read_optional("outputs/tables/var_backtesting_model_comparison.rds",
                                  "outputs/tables/var_backtesting_model_comparison.csv",
                                  "VaR backtesting model comparison",
                                  required = TRUE)
violation_dates_in <- read_optional("outputs/tables/var_violation_dates.rds",
                                    "outputs/tables/var_violation_dates.csv",
                                    "VaR violation dates")

# Helper to coerce a column to Date if present.
to_date_col <- function(df, col) {
  if (!is.null(df) && col %in% names(df)) df[[col]] <- as.Date(df[[col]])
  df
}

prices              <- to_date_col(prices_in$data,         "date")
returns             <- to_date_col(returns_in$data,        "date")
ret_summary_df      <- to_date_col(to_date_col(ret_summary_in$data, "start_date"), "end_date")
tail_diag_df        <- to_date_col(to_date_col(tail_diag_in$data,   "start_date"), "end_date")
extreme_loss_df     <- to_date_col(extreme_loss_in$data,   "date")
roll_vol_df         <- to_date_col(roll_vol_in$data,       "date")
garch_outputs       <- to_date_col(garch_out_in$data,      "date")
garch_params_df     <- garch_params_in$data
garch_summary_df    <- to_date_col(to_date_col(garch_summ_in$data, "start_date"), "end_date")
evt_params_df       <- evt_params_in$data
evt_threshold_df    <- evt_thr_in$data
evt_tailq_df        <- evt_tailq_in$data
var_es_long_df      <- to_date_col(to_date_col(to_date_col(var_es_long_in$data,
                                  "start_date"), "end_date"), "estimation_date")
var_es_wide_df      <- var_es_wide_in$data
var_es_rank_df      <- var_es_rank_in$data
bt_series           <- to_date_col(bt_series_in$data,      "date")
bt_summary_df       <- to_date_col(to_date_col(bt_summary_in$data,
                                  "first_backtest_date"), "last_backtest_date")
kupiec_df           <- kupiec_in$data
christoffersen_df   <- chris_in$data
bt_comparison_df    <- bt_comparison_in$data
violation_dates_df  <- to_date_col(violation_dates_in$data, "date")

# Column validation for the must-have inputs (defensive)
check_required_columns(prices,
  c("date", "symbol", "asset", "adjusted"))
check_required_columns(returns,
  c("date", "symbol", "asset", "adjusted", "log_return", "loss"))
check_required_columns(tail_diag_df,
  c("symbol", "asset", "skewness", "excess_kurtosis",
    "jarque_bera_p_value", "arch_lm_p_value"))
check_required_columns(garch_outputs,
  c("date", "symbol", "asset", "conditional_mean", "conditional_volatility"))
check_required_columns(evt_params_df,
  c("symbol", "asset", "threshold_probability", "threshold",
    "exceedance_rate", "gpd_shape", "gpd_scale", "fit_status"))
check_required_columns(var_es_long_df,
  c("symbol", "asset", "model", "confidence_level",
    "var_loss", "expected_shortfall_loss"))
check_required_columns(bt_series,
  c("date", "symbol", "asset", "model", "confidence_level",
    "loss", "var_loss", "violation"))
check_required_columns(bt_comparison_df,
  c("symbol", "asset", "model", "confidence_level",
    "violation_ratio", "model_rank"))

# Duplicate / sign / coherence checks (warnings only) -----------------------
warning_msgs <- character(0)

check_dups <- function(df, name, key_cols = c("date", "symbol")) {
  if (is.null(df)) return()
  if (!all(key_cols %in% names(df))) return()
  d <- df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(key_cols))) |>
    dplyr::summarise(n = dplyr::n(), .groups = "drop") |>
    dplyr::filter(n > 1)
  if (nrow(d) > 0) {
    msg <- paste0(nrow(d), " duplicated (",
                  paste(key_cols, collapse = "+"),
                  ") row(s) in ", name, ".")
    warning(msg, call. = FALSE)
    warning_msgs <<- c(warning_msgs, msg)
  }
}
check_dups(prices,        "prices")
check_dups(returns,       "returns")
check_dups(garch_outputs, "garch_outputs")
# bt_series is long-format: the unique key is (date, symbol, model, confidence_level).
check_dups(bt_series,     "var_backtest_series",
           key_cols = c("date", "symbol", "model", "confidence_level"))

if (!is.null(var_es_long_df)) {
  neg_var <- var_es_long_df |>
    dplyr::filter(!is.na(var_loss) & var_loss < 0)
  if (nrow(neg_var) > 0) {
    msg <- paste0(nrow(neg_var), " negative VaR estimate(s) in var_es_estimates.")
    warning(msg, call. = FALSE)
    warning_msgs <- c(warning_msgs, msg)
  }
  neg_es <- var_es_long_df |>
    dplyr::filter(!is.na(expected_shortfall_loss) & expected_shortfall_loss < 0)
  if (nrow(neg_es) > 0) {
    msg <- paste0(nrow(neg_es), " negative ES estimate(s) in var_es_estimates.")
    warning(msg, call. = FALSE)
    warning_msgs <- c(warning_msgs, msg)
  }
  es_lt_var <- var_es_long_df |>
    dplyr::filter(!is.na(var_loss) & !is.na(expected_shortfall_loss) &
                  expected_shortfall_loss < var_loss)
  if (nrow(es_lt_var) > 0) {
    msg <- paste0(nrow(es_lt_var), " row(s) where ES < VaR in var_es_estimates.")
    warning(msg, call. = FALSE)
    warning_msgs <- c(warning_msgs, msg)
  }
}

if (!is.null(bt_comparison_df)) {
  missing_rank <- bt_comparison_df |>
    dplyr::filter(is.na(model_rank))
  if (nrow(missing_rank) > 0) {
    msg <- paste0(nrow(missing_rank), " row(s) with missing model_rank in backtesting comparison.")
    warning(msg, call. = FALSE)
    warning_msgs <- c(warning_msgs, msg)
  }
}

# GARCH-EVT availability at 99%
if (!is.null(var_es_long_df)) {
  gevt_99 <- var_es_long_df |>
    dplyr::filter(model == "GARCH-EVT", confidence_level == 0.99)
  missing_gevt_99 <- gevt_99 |>
    dplyr::filter(is.na(var_loss) | is.na(expected_shortfall_loss))
  if (nrow(missing_gevt_99) > 0) {
    msg <- paste0("GARCH-EVT 99% VaR or ES missing for: ",
                  paste(missing_gevt_99$symbol, collapse = ", "), ".")
    warning(msg, call. = FALSE)
    warning_msgs <- c(warning_msgs, msg)
  }
}

# Common ggplot theme -------------------------------------------------------
report_theme <- ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold", size = 14),
    plot.subtitle    = ggplot2::element_text(colour = "grey25"),
    strip.text       = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position  = "bottom"
  )

MODEL_PALETTE <- c(
  "Historical" = "#1f77b4",
  "Normal"     = "#2ca02c",
  "GARCH"      = "#ff7f0e",
  "GARCH-EVT"  = "#d62728"
)

# ---- Figures --------------------------------------------------------------
generated_figures <- character(0)
failed_figures    <- character(0)

safe_save_figure <- function(plot, filename) {
  ok <- tryCatch({
    save_report_plot(plot, filename)
    TRUE
  }, error = function(e) {
    warning("Failed to save figure '", filename, "': ", conditionMessage(e),
            call. = FALSE)
    FALSE
  })
  if (ok) {
    generated_figures <<- c(generated_figures, filename)
  } else {
    failed_figures <<- c(failed_figures, filename)
  }
}

# (a) Adjusted price series
p_prices <- ggplot2::ggplot(
  apply_factor_order(prices),
  ggplot2::aes(x = date, y = adjusted)
) +
  ggplot2::geom_line(colour = "steelblue", linewidth = 0.4) +
  ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = "Date", y = "Adjusted close price",
    title = "Daily adjusted close prices",
    subtitle = "Yahoo Finance; 2015-01 onwards"
  ) +
  report_theme
safe_save_figure(p_prices, "adjusted_price_series.png")

# (b) Daily log returns
p_returns_ts <- ggplot2::ggplot(
  apply_factor_order(returns),
  ggplot2::aes(x = date, y = log_return)
) +
  ggplot2::geom_line(colour = "steelblue", linewidth = 0.3) +
  ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = "Date", y = "Log return",
    title = "Daily log returns by asset"
  ) +
  report_theme
safe_save_figure(p_returns_ts, "report_returns_time_series.png")

# (c) Return density vs Normal: per-asset Normal overlay
density_overlay <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::summarise(
    mu = mean(log_return, na.rm = TRUE),
    sg = stats::sd(log_return, na.rm = TRUE),
    lo = min(log_return, na.rm = TRUE),
    hi = max(log_return, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    grid = purrr::pmap(list(lo, hi, mu, sg), function(lo, hi, mu, sg) {
      x <- seq(lo, hi, length.out = 400)
      tibble::tibble(x = x, density = stats::dnorm(x, mean = mu, sd = sg))
    })
  ) |>
  dplyr::select(symbol, asset, grid) |>
  tidyr::unnest(grid) |>
  apply_factor_order()

p_density <- ggplot2::ggplot(
  apply_factor_order(returns),
  ggplot2::aes(x = log_return)
) +
  ggplot2::geom_density(fill = "steelblue", alpha = 0.35, colour = NA) +
  ggplot2::geom_line(
    data = density_overlay,
    ggplot2::aes(x = x, y = density),
    colour = "firebrick", linewidth = 0.7
  ) +
  ggplot2::facet_wrap(~ asset, scales = "free") +
  ggplot2::labs(
    x = "Log return", y = "Density",
    title = "Empirical return density vs. Normal",
    subtitle = "Blue: empirical kernel density; red: Normal(μ, σ)"
  ) +
  report_theme
safe_save_figure(p_density, "report_return_density_vs_normal.png")

# (d) Normal Q-Q
p_qq <- ggplot2::ggplot(
  apply_factor_order(returns),
  ggplot2::aes(sample = log_return)
) +
  ggplot2::stat_qq(size = 0.6, alpha = 0.5, colour = "steelblue") +
  ggplot2::stat_qq_line(colour = "firebrick") +
  ggplot2::facet_wrap(~ asset, scales = "free") +
  ggplot2::labs(
    x = "Theoretical Normal quantiles", y = "Sample quantiles",
    title = "Normal Q-Q plot of daily log returns"
  ) +
  report_theme
safe_save_figure(p_qq, "report_return_qq_normal.png")

# (e) Rolling volatility (annualised 60-day)
if (!is.null(roll_vol_df)) {
  p_rolling <- ggplot2::ggplot(
    apply_factor_order(dplyr::filter(roll_vol_df,
                                     !is.na(rolling_volatility_60d_annualised))),
    ggplot2::aes(x = date, y = rolling_volatility_60d_annualised)
  ) +
    ggplot2::geom_line(colour = "darkorange", linewidth = 0.4) +
    ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
    ggplot2::labs(
      x = "Date",
      y = expression(sigma[60] %*% sqrt(252)),
      title = "Annualised 60-day rolling volatility"
    ) +
    report_theme
  safe_save_figure(p_rolling, "report_rolling_volatility_60d.png")
} else {
  warning("Rolling volatility input missing; skipping report_rolling_volatility_60d.png.",
          call. = FALSE)
  failed_figures <- c(failed_figures, "report_rolling_volatility_60d.png")
}

# (f) GARCH conditional volatility
p_garch_vol <- ggplot2::ggplot(
  apply_factor_order(garch_outputs),
  ggplot2::aes(x = date, y = conditional_volatility)
) +
  ggplot2::geom_line(colour = "darkorange", linewidth = 0.4) +
  ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = "Date", y = expression(sigma[t]),
    title = "GARCH(1,1)-std conditional volatility"
  ) +
  report_theme
safe_save_figure(p_garch_vol, "report_garch_conditional_volatility.png")

# (g) Mean residual life plot
if (!is.null(evt_threshold_df)) {
  p_mrl <- ggplot2::ggplot(
    apply_factor_order(evt_threshold_df),
    ggplot2::aes(x = threshold, y = mean_excess)
  ) +
    ggplot2::geom_line(colour = "steelblue") +
    ggplot2::geom_point(size = 1.4, colour = "steelblue") +
    ggplot2::facet_wrap(~ asset, scales = "free") +
    ggplot2::labs(
      x = "Threshold u  (standardised-loss units)",
      y = "Mean excess  E[X - u | X > u]",
      title = "Mean residual life plot for GPD threshold selection"
    ) +
    report_theme
  safe_save_figure(p_mrl, "report_evt_mean_residual_life.png")
} else {
  warning("EVT threshold diagnostics missing; skipping report_evt_mean_residual_life.png.",
          call. = FALSE)
  failed_figures <- c(failed_figures, "report_evt_mean_residual_life.png")
}

# (h) EVT tail fit (fitted standardised-loss quantile curve)
if (!is.null(evt_tailq_df)) {
  p_tail <- ggplot2::ggplot(
    apply_factor_order(dplyr::filter(evt_tailq_df,
                                     !is.na(evt_standardised_loss_quantile))),
    ggplot2::aes(x = target_probability,
                 y = evt_standardised_loss_quantile)
  ) +
    ggplot2::geom_line(colour = "firebrick", linewidth = 0.7) +
    ggplot2::geom_point(size = 2.4, colour = "firebrick") +
    ggplot2::facet_wrap(~ asset, scales = "free_y") +
    ggplot2::labs(
      x = "Target probability  p",
      y = "Fitted standardised-loss quantile  q_p",
      title = "EVT tail fit (POT-GPD) on standardised residual losses",
      subtitle = "Higher quantiles probe deeper into the tail"
    ) +
    report_theme
  safe_save_figure(p_tail, "report_evt_tail_fit.png")
} else {
  warning("EVT tail quantile diagnostics missing; skipping report_evt_tail_fit.png.",
          call. = FALSE)
  failed_figures <- c(failed_figures, "report_evt_tail_fit.png")
}

# (i) VaR model comparison
p_var_cmp <- ggplot2::ggplot(
  apply_factor_order(var_es_long_df),
  ggplot2::aes(x = model, y = var_loss, fill = model)
) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(
    ggplot2::aes(label = ifelse(is.na(var_loss), "NA",
                                sprintf("%.3f", var_loss))),
    vjust = -0.3, size = 3.2
  ) +
  ggplot2::scale_fill_manual(values = MODEL_PALETTE, guide = "none") +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = NULL, y = "VaR (positive loss)",
    title = "Value-at-Risk across models",
    subtitle = "Latest-state estimate; positive-loss convention"
  ) +
  report_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))
safe_save_figure(p_var_cmp, "report_var_model_comparison.png")

# (j) ES model comparison
p_es_cmp <- ggplot2::ggplot(
  apply_factor_order(var_es_long_df),
  ggplot2::aes(x = model, y = expected_shortfall_loss, fill = model)
) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(
    ggplot2::aes(label = ifelse(is.na(expected_shortfall_loss), "NA",
                                sprintf("%.3f", expected_shortfall_loss))),
    vjust = -0.3, size = 3.2
  ) +
  ggplot2::scale_fill_manual(values = MODEL_PALETTE, guide = "none") +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = NULL, y = "Expected Shortfall (positive loss)",
    title = "Expected Shortfall across models"
  ) +
  report_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))
safe_save_figure(p_es_cmp, "report_es_model_comparison.png")

# (k) 99% VaR exceedance chart
bt_99 <- bt_series |>
  dplyr::filter(confidence_level == 0.99) |>
  apply_factor_order()
bt_99_violations <- dplyr::filter(bt_99, violation)

p_exceed <- ggplot2::ggplot(bt_99, ggplot2::aes(x = date, y = loss)) +
  ggplot2::geom_segment(
    ggplot2::aes(xend = date, yend = 0),
    colour = "grey80", linewidth = 0.2
  ) +
  ggplot2::geom_line(
    ggplot2::aes(y = var_loss, colour = model),
    linewidth = 0.4
  ) +
  ggplot2::geom_point(
    data = bt_99_violations,
    ggplot2::aes(x = date, y = loss),
    colour = "firebrick", size = 0.8
  ) +
  ggplot2::scale_colour_manual(values = MODEL_PALETTE) +
  ggplot2::facet_grid(asset ~ model, scales = "free_y") +
  ggplot2::labs(
    x = "Date", y = "Daily loss", colour = NULL,
    title = "99% VaR exceedances by model and asset",
    subtitle = "Coloured line: VaR; red point: realised loss exceeds VaR"
  ) +
  report_theme
safe_save_figure(p_exceed, "report_var_exceedance_chart_99.png")

# (l) Violation ratio comparison
if (!is.null(bt_summary_df)) {
  p_ratio <- ggplot2::ggplot(
    apply_factor_order(bt_summary_df),
    ggplot2::aes(x = model, y = violation_ratio, fill = model)
  ) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f", violation_ratio)),
      vjust = -0.3, size = 3.2
    ) +
    ggplot2::scale_fill_manual(values = MODEL_PALETTE, guide = "none") +
    ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
    ggplot2::labs(
      x = NULL, y = "Violation ratio  (actual / expected)",
      title = "VaR violation ratio across models",
      subtitle = "Dashed line: 1.00 (perfect coverage)"
    ) +
    report_theme +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))
  safe_save_figure(p_ratio, "report_var_violation_ratio_comparison.png")
} else {
  warning("Backtesting summary missing; skipping report_var_violation_ratio_comparison.png.",
          call. = FALSE)
  failed_figures <- c(failed_figures, "report_var_violation_ratio_comparison.png")
}

# (m) Rolling VaR comparison
p_rolling_var <- ggplot2::ggplot(
  apply_factor_order(bt_series),
  ggplot2::aes(x = date, y = var_loss, colour = model)
) +
  ggplot2::geom_line(linewidth = 0.35) +
  ggplot2::scale_colour_manual(values = MODEL_PALETTE) +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = "Date", y = "VaR (positive loss)", colour = NULL,
    title = "Rolling / date-specific VaR series by model"
  ) +
  report_theme
safe_save_figure(p_rolling_var, "report_rolling_var_comparison.png")

# (n) Model ranking chart
p_rank <- ggplot2::ggplot(
  apply_factor_order(bt_comparison_df),
  ggplot2::aes(x = model, y = model_rank, fill = model)
) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(
    ggplot2::aes(label = ifelse(model_rank == 1L, "BEST", as.character(model_rank))),
    vjust = -0.3, size = 3.2, fontface = "bold"
  ) +
  ggplot2::scale_fill_manual(values = MODEL_PALETTE, guide = "none") +
  ggplot2::scale_y_reverse(breaks = 1:4) +  # rank 1 (best) at top
  ggplot2::facet_grid(asset ~ confidence_label) +
  ggplot2::labs(
    x = NULL, y = "Backtest rank  (1 = best; axis reversed)",
    title = "Backtesting model rank per asset and confidence level",
    subtitle = "Ranking by violation_ratio closest to 1, tie-broken by Kupiec then Christoffersen p-values"
  ) +
  report_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))
safe_save_figure(p_rank, "report_backtesting_model_rank.png")

# ---- Report-ready tables --------------------------------------------------
generated_tables <- character(0)
empty_table_warns <- character(0)

emit_report_table <- function(data, name) {
  if (is.null(data)) {
    warning("Source missing; cannot write ", name, ".", call. = FALSE)
    return(invisible(NULL))
  }
  if (nrow(data) == 0) {
    msg <- paste0("Report table ", name, " is empty.")
    warning(msg, call. = FALSE)
    empty_table_warns <<- c(empty_table_warns, msg)
  }
  save_report_table(data, name)
  generated_tables <<- c(generated_tables, name)
}

# 01 returns summary
emit_report_table(
  if (!is.null(ret_summary_df)) apply_factor_order(ret_summary_df) |>
    dplyr::arrange(symbol)
  else NULL,
  "table_01_returns_summary"
)

# 02 tail diagnostics: select the spec's columns
table_02 <- if (!is.null(tail_diag_df)) {
  tail_diag_df |>
    dplyr::select(
      symbol, asset,
      dplyr::any_of(c("n_obs", "start_date", "end_date")),
      dplyr::any_of(c("mean_return", "sd_return")),
      dplyr::any_of("skewness"),
      dplyr::any_of("excess_kurtosis"),
      dplyr::any_of("jarque_bera_statistic"),
      dplyr::any_of("jarque_bera_p_value"),
      dplyr::any_of("arch_lm_statistic"),
      dplyr::any_of("arch_lm_p_value"),
      dplyr::any_of(c("q01_return", "q99_loss"))
    ) |>
    apply_factor_order() |>
    dplyr::arrange(symbol)
} else NULL
emit_report_table(table_02, "table_02_tail_diagnostics")

# 03 extreme loss observations (top 10 per asset)
emit_report_table(
  if (!is.null(extreme_loss_df)) extreme_loss_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, loss_rank)
  else NULL,
  "table_03_extreme_loss_observations"
)

# 04 GARCH model summary
emit_report_table(
  if (!is.null(garch_summary_df)) garch_summary_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol)
  else NULL,
  "table_04_garch_model_summary"
)

# 05 GARCH parameter estimates
emit_report_table(
  if (!is.null(garch_params_df)) garch_params_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, parameter)
  else NULL,
  "table_05_garch_parameter_estimates"
)

# 06 EVT parameter estimates
emit_report_table(
  evt_params_df |> apply_factor_order() |> dplyr::arrange(symbol),
  "table_06_evt_parameter_estimates"
)

# 07 EVT tail quantiles
emit_report_table(
  if (!is.null(evt_tailq_df)) evt_tailq_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, target_probability)
  else NULL,
  "table_07_evt_tail_quantiles"
)

# 08 VaR / ES estimates (long)
emit_report_table(
  var_es_long_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, confidence_level, model),
  "table_08_var_es_estimates"
)

# 09 VaR / ES comparison (wide)
emit_report_table(
  if (!is.null(var_es_wide_df)) var_es_wide_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, confidence_level)
  else NULL,
  "table_09_var_es_comparison"
)

# 10 VaR / ES model ranking
emit_report_table(
  if (!is.null(var_es_rank_df)) var_es_rank_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, confidence_level,
                   dplyr::coalesce(var_rank_desc, 99L))
  else NULL,
  "table_10_var_es_model_ranking"
)

# 11 VaR backtesting summary
emit_report_table(
  if (!is.null(bt_summary_df)) bt_summary_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, confidence_level, model)
  else NULL,
  "table_11_var_backtesting_summary"
)

# 12 Kupiec UC test
emit_report_table(
  if (!is.null(kupiec_df)) kupiec_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, confidence_level, model)
  else NULL,
  "table_12_kupiec_uc_test"
)

# 13 Christoffersen independence test
emit_report_table(
  if (!is.null(christoffersen_df)) christoffersen_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, confidence_level, model)
  else NULL,
  "table_13_christoffersen_independence_test"
)

# 14 Backtesting model comparison
emit_report_table(
  bt_comparison_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, confidence_level, model_rank),
  "table_14_backtesting_model_comparison"
)

# 15 Violation dates
emit_report_table(
  if (!is.null(violation_dates_df)) violation_dates_df |>
    apply_factor_order() |>
    dplyr::arrange(symbol, model, confidence_level, date)
  else NULL,
  "table_15_var_violation_dates"
)

# ---- Project dashboard (table 16) ----------------------------------------
# Pull together the headline numbers per asset for executive reading.

# Latest VaR estimates at 99% from the wide comparison (if available).
if (!is.null(var_es_wide_df)) {
  wide_99 <- var_es_wide_df |>
    dplyr::filter(confidence_level == 0.99) |>
    dplyr::select(symbol, asset,
                  historical_var_99 = historical_var,
                  normal_var_99     = normal_var,
                  garch_var_99      = garch_var,
                  garch_evt_var_99  = garch_evt_var)
} else {
  wide_99 <- var_es_long_df |>
    dplyr::filter(confidence_level == 0.99) |>
    dplyr::select(symbol, asset, model, var_loss) |>
    tidyr::pivot_wider(
      names_from   = model,
      values_from  = var_loss,
      names_glue   = "{tolower(gsub('-','_',.name))}_var_99"
    )
}

# Best backtest model and ratio at 99% (model_rank = 1).
best_99 <- bt_comparison_df |>
  dplyr::filter(confidence_level == 0.99, model_rank == 1L) |>
  dplyr::select(symbol, asset,
                best_backtest_model_99 = model,
                best_backtest_violation_ratio_99 = violation_ratio)

# Returns summary basics.
ret_basic <- if (!is.null(ret_summary_df)) {
  ret_summary_df |>
    dplyr::select(symbol, asset,
                  sample_start = start_date,
                  sample_end   = end_date,
                  n_returns,
                  dplyr::any_of("max_loss"))
} else {
  returns |>
    dplyr::group_by(symbol, asset) |>
    dplyr::summarise(
      sample_start = min(date),
      sample_end   = max(date),
      n_returns    = dplyr::n(),
      max_loss     = max(loss, na.rm = TRUE),
      .groups      = "drop"
    )
}

tail_basic <- tail_diag_df |>
  dplyr::select(symbol, asset, skewness, excess_kurtosis)

garch_basic <- if (!is.null(garch_summary_df)) {
  garch_summary_df |>
    dplyr::select(symbol, asset,
                  garch_persistence = alpha1_plus_beta1)
} else {
  tibble::tibble(symbol = character(0), asset = character(0),
                 garch_persistence = numeric(0))
}

evt_basic <- evt_params_df |>
  dplyr::select(symbol, asset,
                evt_shape = gpd_shape,
                evt_scale = gpd_scale)

dashboard <- ret_basic |>
  dplyr::left_join(tail_basic,  by = c("symbol", "asset")) |>
  dplyr::left_join(garch_basic, by = c("symbol", "asset")) |>
  dplyr::left_join(evt_basic,   by = c("symbol", "asset")) |>
  dplyr::left_join(wide_99,     by = c("symbol", "asset")) |>
  dplyr::left_join(best_99,     by = c("symbol", "asset")) |>
  apply_factor_order() |>
  dplyr::arrange(symbol) |>
  dplyr::select(
    symbol, asset,
    sample_start, sample_end, n_returns,
    dplyr::any_of("max_loss"),
    skewness, excess_kurtosis,
    garch_persistence,
    evt_shape, evt_scale,
    historical_var_99, normal_var_99,
    garch_var_99, garch_evt_var_99,
    best_backtest_model_99,
    best_backtest_violation_ratio_99
  )

emit_report_table(dashboard, "table_16_project_dashboard")

# ---- Output inventory & missing outputs ----------------------------------
fig_specs <- tibble::tibble(
  file_path = file.path("outputs/figures", c(
    "adjusted_price_series.png",
    "report_returns_time_series.png",
    "report_return_density_vs_normal.png",
    "report_return_qq_normal.png",
    "report_rolling_volatility_60d.png",
    "report_garch_conditional_volatility.png",
    "report_evt_mean_residual_life.png",
    "report_evt_tail_fit.png",
    "report_var_model_comparison.png",
    "report_es_model_comparison.png",
    "report_var_exceedance_chart_99.png",
    "report_var_violation_ratio_comparison.png",
    "report_rolling_var_comparison.png",
    "report_backtesting_model_rank.png"
  )),
  output_type = "figure"
)

report_table_names <- c(
  "table_01_returns_summary",
  "table_02_tail_diagnostics",
  "table_03_extreme_loss_observations",
  "table_04_garch_model_summary",
  "table_05_garch_parameter_estimates",
  "table_06_evt_parameter_estimates",
  "table_07_evt_tail_quantiles",
  "table_08_var_es_estimates",
  "table_09_var_es_comparison",
  "table_10_var_es_model_ranking",
  "table_11_var_backtesting_summary",
  "table_12_kupiec_uc_test",
  "table_13_christoffersen_independence_test",
  "table_14_backtesting_model_comparison",
  "table_15_var_violation_dates",
  "table_16_project_dashboard"
)
rpt_specs <- tibble::tibble(
  file_path = c(
    file.path("outputs/tables/report_ready", paste0(report_table_names, ".csv")),
    file.path("outputs/tables/report_ready", paste0(report_table_names, ".rds"))
  ),
  output_type = "report_ready_table"
)

# Existing analytical tables (for completeness in the inventory)
analytical_tables <- c(
  "returns_summary", "tail_diagnostics", "extreme_loss_observations",
  "garch_parameter_estimates", "garch_model_summary", "garch_model_failures",
  "evt_parameter_estimates", "evt_threshold_diagnostics",
  "evt_tail_quantile_diagnostics",
  "baseline_var_estimates", "baseline_var_comparison",
  "var_es_estimates", "var_es_comparison", "var_es_model_ranking",
  "garch_evt_var_es_components",
  "var_backtesting_summary", "kupiec_uc_test",
  "christoffersen_independence_test",
  "var_backtesting_model_comparison", "var_violation_dates"
)
ana_specs <- tibble::tibble(
  file_path = c(
    file.path("outputs/tables", paste0(analytical_tables, ".csv")),
    file.path("outputs/tables", paste0(analytical_tables, ".rds"))
  ),
  output_type = "table"
)

# Processed data
proc_data_files <- c(
  "returns_daily", "rolling_volatility_60d",
  "garch_outputs", "evt_exceedances",
  "var_backtest_series"
)
proc_specs <- tibble::tibble(
  file_path = c(
    file.path("data/processed", paste0(proc_data_files, ".csv")),
    file.path("data/processed", paste0(proc_data_files, ".rds"))
  ),
  output_type = "processed_data"
)

all_specs <- dplyr::bind_rows(fig_specs, rpt_specs, ana_specs, proc_specs)
inventory <- build_output_inventory(all_specs)

inventory_paths <- write_csv_and_rds(
  inventory,
  base_path = "outputs/tables/output_inventory"
)

missing_outputs <- dplyr::filter(inventory, !exists)
missing_paths <- write_csv_and_rds(
  missing_outputs,
  base_path = "outputs/tables/missing_outputs"
)

if (nrow(missing_outputs) > 0) {
  msg <- paste0(nrow(missing_outputs),
                " expected output file(s) missing after run; ",
                "see outputs/tables/missing_outputs.csv.")
  warning(msg, call. = FALSE)
  warning_msgs <- c(warning_msgs, msg)
}

if (length(failed_figures) > 0) {
  msg <- paste0(length(failed_figures), " figure(s) failed to render: ",
                paste(failed_figures, collapse = ", "), ".")
  warning_msgs <- c(warning_msgs, msg)
}

# ---- Console summary ------------------------------------------------------
inputs_present <- list(
  prices_in, returns_in, ret_summary_in, tail_diag_in, extreme_loss_in,
  roll_vol_in, garch_out_in, garch_params_in, garch_summ_in,
  evt_params_in, evt_thr_in, evt_tailq_in,
  var_es_long_in, var_es_wide_in, var_es_rank_in,
  bt_series_in, bt_summary_in, kupiec_in, chris_in,
  bt_comparison_in, violation_dates_in
)
n_inputs_total   <- length(inputs_present)
n_inputs_present <- sum(vapply(inputs_present, function(x) x$present, logical(1)))

cat("\n--- Output Generation Summary -----------------------------\n")
cat("Inputs available   : ", n_inputs_present, "/", n_inputs_total, "\n", sep = "")
cat("Figures generated  : ", length(generated_figures), "\n", sep = "")
cat("Tables generated   : ", length(generated_tables),  "\n", sep = "")
cat("Total expected     : ", nrow(inventory),           "\n", sep = "")
cat("Total present      : ", sum(inventory$exists),     "\n", sep = "")
cat("Total missing      : ", nrow(missing_outputs),     "\n", sep = "")
cat("Inventory at       : ", inventory_paths$csv,       "\n", sep = "")
cat("Missing list at    : ", missing_paths$csv,         "\n", sep = "")

cat("\nFigures written:\n")
for (f in generated_figures) cat("  - outputs/figures/", f, "\n", sep = "")

cat("\nReport-ready tables (CSV+RDS):\n")
for (t in generated_tables) {
  cat("  - outputs/tables/report_ready/", t, ".{csv,rds}\n", sep = "")
}

if (length(warning_msgs) > 0) {
  cat("\nWarnings:\n")
  for (m in warning_msgs) cat("  - ", m, "\n", sep = "")
} else {
  cat("\nNo warnings.\n")
}
cat("-----------------------------------------------------------\n")

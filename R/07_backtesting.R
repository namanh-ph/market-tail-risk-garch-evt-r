# ----------------------------------------------------------------------------
# 07_backtesting.R
#
# Purpose:
#   Backtest the four VaR models (Historical, Normal, GARCH, GARCH-EVT) at
#   95% and 99% confidence levels against realised return-side losses.
#   For each (asset, model, confidence_level) we produce a daily series of
#   VaR, a violation indicator, summary statistics, Kupiec unconditional
#   coverage tests, Christoffersen independence tests, model rankings, and
#   the list of violation dates.
#
# Backtesting design:
#   - Rolling Historical & Normal VaR use a strict prior-only window
#     (window = 500). Their VaR for date t depends on the 500 observations
#     preceding t (no look-ahead).
#   - GARCH VaR uses the date-specific conditional mean / volatility from
#     04_garch_model.R.
#   - GARCH-EVT VaR uses the date-specific GARCH state combined with FIXED
#     EVT parameters fitted on the full standardised-residual sample (per
#     05_evt_model.R). This is an acceptable approximation at this project
#     stage and is recorded in the method_note column.
#   - All models are aligned to begin backtesting on the same date: the
#     first date for which Historical / Normal rolling VaR is available,
#     so that summary counts and tests are comparable.
#
# Expected inputs (RDS preferred, CSV fallback):
#   - data/processed/returns_daily.{rds,csv}
#   - data/processed/garch_outputs.{rds,csv}
#   - outputs/tables/evt_parameter_estimates.{rds,csv}
#
# Expected outputs:
#   Tables:
#     - data/processed/var_backtest_series.{csv,rds}              (long daily)
#     - outputs/tables/var_backtesting_summary.{csv,rds}
#     - outputs/tables/kupiec_uc_test.{csv,rds}
#     - outputs/tables/christoffersen_independence_test.{csv,rds}
#     - outputs/tables/var_backtesting_model_comparison.{csv,rds}
#     - outputs/tables/var_violation_dates.{csv,rds}
#   Figures (PNG):
#     - outputs/figures/var_exceedance_chart.png        (99% only)
#     - outputs/figures/var_violation_ratio_comparison.png
#     - outputs/figures/kupiec_p_value_comparison.png
#     - outputs/figures/christoffersen_p_value_comparison.png
#     - outputs/figures/rolling_var_comparison.png
#
# Notes:
#   - Run from the project root (e.g. `Rscript R/07_backtesting.R`).
#   - This script intentionally does NOT write the Quarto report.
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(janitor)
  library(ggplot2)
  library(zoo)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

ensure_dir(c(
  "data/processed",
  "outputs/tables",
  "outputs/figures"
))

# Configuration -------------------------------------------------------------
confidence_levels <- c(0.95, 0.99)
backtest_window   <- 500L
model_levels      <- c("Historical", "Normal", "GARCH", "GARCH-EVT")

method_notes <- c(
  "Historical" = "Rolling empirical VaR using prior 500 losses",
  "Normal"     = "Rolling normal VaR using prior 500 returns",
  "GARCH"      = "Date-specific GARCH conditional mean and volatility with normal innovation approximation",
  "GARCH-EVT"  = "Date-specific GARCH state scaled by fixed EVT standardised residual tail estimate"
)

ok_fit_statuses <- c("success", "successful", "fitted", "ok")

# Read inputs ---------------------------------------------------------------
returns_input <- safe_read_rds_or_csv(
  rds_path = "data/processed/returns_daily.rds",
  csv_path = "data/processed/returns_daily.csv"
)
returns_raw     <- returns_input$data
returns_path_in <- returns_input$path

garch_input <- safe_read_rds_or_csv(
  rds_path = "data/processed/garch_outputs.rds",
  csv_path = "data/processed/garch_outputs.csv"
)
garch_raw     <- garch_input$data
garch_path_in <- garch_input$path

evt_input <- safe_read_rds_or_csv(
  rds_path = "outputs/tables/evt_parameter_estimates.rds",
  csv_path = "outputs/tables/evt_parameter_estimates.csv"
)
evt_raw     <- evt_input$data
evt_path_in <- evt_input$path

message("Returns read         : ", nrow(returns_raw), " rows from ", returns_path_in)
message("GARCH outputs read   : ", nrow(garch_raw),   " rows from ", garch_path_in)
message("EVT parameters read  : ", nrow(evt_raw),     " rows from ", evt_path_in)

# Column validation ---------------------------------------------------------
check_required_columns(
  returns_raw,
  c("date", "symbol", "asset", "adjusted", "log_return", "loss")
)
check_required_columns(
  garch_raw,
  c("date", "symbol", "asset", "log_return", "loss",
    "conditional_mean", "conditional_volatility",
    "residual", "standardised_residual", "std_resid_loss")
)
check_required_columns(
  evt_raw,
  c("symbol", "asset", "threshold_probability", "threshold",
    "n_obs", "n_exceedances", "exceedance_rate",
    "gpd_shape", "gpd_scale", "fit_status")
)

# Returns: coerce + clean ---------------------------------------------------
returns_typed <- returns_raw |>
  dplyr::mutate(
    date       = as.Date(date),
    log_return = suppressWarnings(as.numeric(log_return)),
    loss       = suppressWarnings(as.numeric(loss))
  )

ret_non_finite <- sum(
  !is.finite(returns_typed$log_return) | !is.finite(returns_typed$loss)
)
if (ret_non_finite > 0) {
  warning("Removing ", ret_non_finite,
          " return rows with missing / non-finite log_return / loss.",
          call. = FALSE)
}

returns_clean <- returns_typed |>
  dplyr::filter(is.finite(log_return), is.finite(loss)) |>
  dplyr::arrange(symbol, date)

if (nrow(returns_clean) == 0) {
  stop("No valid return observations remain after cleaning.", call. = FALSE)
}

ret_dup_rows <- returns_clean |>
  dplyr::count(date, symbol) |>
  dplyr::filter(n > 1)
if (nrow(ret_dup_rows) > 0) {
  warning("Found ", nrow(ret_dup_rows),
          " duplicated date-symbol row(s) in returns input.", call. = FALSE)
}

ret_obs_counts <- returns_clean |>
  dplyr::count(symbol, name = "n_obs") |>
  dplyr::arrange(symbol)
ret_low_obs <- dplyr::filter(ret_obs_counts, n_obs < backtest_window + 100L)
if (nrow(ret_low_obs) > 0) {
  for (j in seq_len(nrow(ret_low_obs))) {
    warning("Symbol '", ret_low_obs$symbol[j],
            "' has only ", ret_low_obs$n_obs[j],
            " valid returns (< ", backtest_window + 100L,
            "); backtest series may be short.",
            call. = FALSE)
  }
}

# GARCH: coerce + clean ----------------------------------------------------
garch_typed <- garch_raw |>
  dplyr::mutate(
    date                   = as.Date(date),
    conditional_mean       = suppressWarnings(as.numeric(conditional_mean)),
    conditional_volatility = suppressWarnings(as.numeric(conditional_volatility))
  )

garch_non_finite <- sum(
  !is.finite(garch_typed$conditional_mean) |
  !is.finite(garch_typed$conditional_volatility) |
  garch_typed$conditional_volatility <= 0
)
if (garch_non_finite > 0) {
  warning("Removing ", garch_non_finite,
          " GARCH rows with missing / non-finite state ",
          "or non-positive conditional_volatility.", call. = FALSE)
}

garch_clean <- garch_typed |>
  dplyr::filter(
    is.finite(conditional_mean),
    is.finite(conditional_volatility),
    conditional_volatility > 0
  ) |>
  dplyr::select(date, symbol, asset,
                conditional_mean, conditional_volatility) |>
  dplyr::arrange(symbol, date)

garch_dup_rows <- garch_clean |>
  dplyr::count(date, symbol) |>
  dplyr::filter(n > 1)
if (nrow(garch_dup_rows) > 0) {
  warning("Found ", nrow(garch_dup_rows),
          " duplicated date-symbol row(s) in GARCH outputs.", call. = FALSE)
}

# EVT params: coerce + filter to fit_ok ------------------------------------
evt_typed <- evt_raw |>
  dplyr::mutate(
    threshold_probability = suppressWarnings(as.numeric(threshold_probability)),
    threshold             = suppressWarnings(as.numeric(threshold)),
    exceedance_rate       = suppressWarnings(as.numeric(exceedance_rate)),
    gpd_shape             = suppressWarnings(as.numeric(gpd_shape)),
    gpd_scale             = suppressWarnings(as.numeric(gpd_scale)),
    fit_status            = as.character(fit_status),
    fit_ok                = tolower(trimws(fit_status)) %in% ok_fit_statuses
  )

evt_non_ok <- dplyr::filter(evt_typed, !fit_ok)
if (nrow(evt_non_ok) > 0) {
  for (j in seq_len(nrow(evt_non_ok))) {
    warning("EVT fit_status for '", evt_non_ok$symbol[j],
            "' is '", evt_non_ok$fit_status[j],
            "'; GARCH-EVT backtesting unavailable for this asset.",
            call. = FALSE)
  }
}

evt_bad_scale <- evt_typed |>
  dplyr::filter(fit_ok & (is.na(gpd_scale) | !is.finite(gpd_scale) | gpd_scale <= 0))
if (nrow(evt_bad_scale) > 0) {
  for (j in seq_len(nrow(evt_bad_scale))) {
    warning("GPD scale (beta) missing / non-finite / non-positive for '",
            evt_bad_scale$symbol[j],
            "'; GARCH-EVT backtesting unavailable for this asset.",
            call. = FALSE)
  }
}

# Per-(asset, confidence_level) EVT standardised-loss VaR, computed once.
# (NA when confidence_level <= threshold_probability or scale invalid.)
evt_std_var_lookup <- tidyr::expand_grid(
  symbol_key       = evt_typed$symbol,
  confidence_level = confidence_levels
) |>
  dplyr::distinct() |>
  dplyr::rename(symbol = symbol_key) |>
  dplyr::left_join(
    evt_typed |>
      dplyr::select(symbol, asset,
                    threshold_probability, threshold,
                    exceedance_rate, gpd_shape, gpd_scale, fit_ok),
    by = "symbol"
  ) |>
  dplyr::mutate(
    evt_std_loss_var = purrr::pmap_dbl(
      list(confidence_level, threshold_probability, threshold,
           exceedance_rate, gpd_shape, gpd_scale, fit_ok),
      function(cl, tp, thr, lam, xi, beta, ok) {
        if (!isTRUE(ok)) return(NA_real_)
        compute_evt_std_loss_var(
          confidence_level      = cl,
          threshold_probability = tp,
          threshold             = thr,
          exceedance_rate       = lam,
          gpd_shape             = xi,
          gpd_scale             = beta
        )
      }
    )
  ) |>
  dplyr::select(symbol, asset, confidence_level, evt_std_loss_var)

evt_below_thr_symbols <- evt_std_var_lookup |>
  dplyr::filter(is.na(evt_std_loss_var)) |>
  dplyr::distinct(symbol, confidence_level)
if (nrow(evt_below_thr_symbols) > 0) {
  for (j in seq_len(nrow(evt_below_thr_symbols))) {
    warning("GARCH-EVT skipped for '", evt_below_thr_symbols$symbol[j],
            "' at confidence_level = ", evt_below_thr_symbols$confidence_level[j],
            " (likely confidence_level <= threshold_probability, or EVT unavailable).",
            call. = FALSE)
  }
}

# Build per-(asset, date) VaR matrix --------------------------------------
returns_with_garch <- returns_clean |>
  dplyr::left_join(garch_clean, by = c("date", "symbol", "asset")) |>
  dplyr::arrange(symbol, date)

# Rolling Historical / Normal VaR per asset.
rolling_var_wide <- returns_with_garch |>
  dplyr::group_by(symbol, asset) |>
  dplyr::arrange(date, .by_group = TRUE) |>
  dplyr::mutate(
    historical_var_95 = compute_rolling_historical_var(loss, backtest_window, 0.95),
    historical_var_99 = compute_rolling_historical_var(loss, backtest_window, 0.99),
    normal_var_95     = compute_rolling_normal_var(log_return, backtest_window, 0.95),
    normal_var_99     = compute_rolling_normal_var(log_return, backtest_window, 0.99),
    garch_var_95      = -conditional_mean + conditional_volatility * stats::qnorm(0.95),
    garch_var_99      = -conditional_mean + conditional_volatility * stats::qnorm(0.99)
  ) |>
  dplyr::ungroup()

# Date-specific GARCH-EVT VaR per (asset, confidence_level).
gevt_long <- rolling_var_wide |>
  dplyr::select(date, symbol, asset,
                conditional_mean, conditional_volatility) |>
  tidyr::crossing(confidence_level = confidence_levels) |>
  dplyr::left_join(evt_std_var_lookup,
                   by = c("symbol", "asset", "confidence_level")) |>
  dplyr::mutate(
    garch_evt_var = dplyr::if_else(
      is.na(evt_std_loss_var) | is.na(conditional_mean) |
      is.na(conditional_volatility) | conditional_volatility <= 0,
      NA_real_,
      -conditional_mean + conditional_volatility * evt_std_loss_var
    )
  ) |>
  dplyr::select(date, symbol, asset, confidence_level, garch_evt_var)

gevt_wide <- gevt_long |>
  tidyr::pivot_wider(
    names_from   = confidence_level,
    values_from  = garch_evt_var,
    names_prefix = "garch_evt_var_"
  ) |>
  dplyr::rename_with(~ sub("0\\.95$", "95", .x), .cols = dplyr::everything()) |>
  dplyr::rename_with(~ sub("0\\.99$", "99", .x), .cols = dplyr::everything())

backtest_wide <- rolling_var_wide |>
  dplyr::left_join(gevt_wide, by = c("date", "symbol", "asset"))

# Align all models to the first date Historical / Normal rolling VaR is
# available, so summary counts are comparable across models.
backtest_aligned <- backtest_wide |>
  dplyr::filter(
    !is.na(historical_var_95) & !is.na(historical_var_99) &
    !is.na(normal_var_95)     & !is.na(normal_var_99)
  )

if (nrow(backtest_aligned) == 0) {
  stop("No backtesting rows after alignment to ",
       backtest_window, "-day burn-in.", call. = FALSE)
}

# Pivot to long: one row per (date, symbol, asset, model, confidence_level)
var_es_long_columns <- c(
  "historical_var_95", "historical_var_99",
  "normal_var_95",     "normal_var_99",
  "garch_var_95",      "garch_var_99",
  "garch_evt_var_95",  "garch_evt_var_99"
)

backtest_long <- backtest_aligned |>
  dplyr::select(date, symbol, asset, log_return, loss,
                dplyr::all_of(var_es_long_columns)) |>
  tidyr::pivot_longer(
    cols      = dplyr::all_of(var_es_long_columns),
    names_to  = c("model_lc", "cl_pct"),
    names_pattern = "(.+)_var_(\\d+)",
    values_to = "var_loss"
  ) |>
  dplyr::mutate(
    confidence_level = as.numeric(cl_pct) / 100,
    alpha            = 1 - confidence_level,
    model = dplyr::case_when(
      model_lc == "historical" ~ "Historical",
      model_lc == "normal"     ~ "Normal",
      model_lc == "garch"      ~ "GARCH",
      model_lc == "garch_evt"  ~ "GARCH-EVT",
      TRUE                      ~ NA_character_
    ),
    method_note = unname(method_notes[model])
  ) |>
  dplyr::filter(!is.na(var_loss)) |>
  dplyr::mutate(
    violation       = loss > var_loss,
    backtest_window = backtest_window
  ) |>
  dplyr::select(
    date, symbol, asset, model,
    confidence_level, alpha,
    log_return, loss, var_loss, violation,
    backtest_window, method_note
  ) |>
  dplyr::arrange(symbol, model, confidence_level, date)

if (nrow(backtest_long) == 0) {
  stop("Final backtesting series is empty.", call. = FALSE)
}
if (all(is.na(backtest_long$var_loss))) {
  stop("All VaR values are missing.", call. = FALSE)
}

# Negative VaR warning
negative_var <- dplyr::filter(backtest_long, !is.na(var_loss) & var_loss < 0)
if (nrow(negative_var) > 0) {
  warning("Found ", nrow(negative_var),
          " row(s) with negative VaR (positive-loss convention violated).",
          call. = FALSE)
}

# Persist daily backtest series
series_paths <- write_csv_and_rds(
  backtest_long,
  base_path = "data/processed/var_backtest_series"
)

# Backtesting summary table -----------------------------------------------
summary_tbl <- backtest_long |>
  dplyr::group_by(symbol, asset, model, confidence_level, alpha) |>
  dplyr::summarise(
    n_backtest              = dplyr::n(),
    actual_violations       = sum(violation),
    expected_violations     = dplyr::first(alpha) * dplyr::n(),
    violation_rate          = actual_violations / n_backtest,
    expected_violation_rate = dplyr::first(alpha),
    violation_ratio         = dplyr::if_else(
      expected_violations > 0,
      actual_violations / expected_violations,
      NA_real_
    ),
    first_backtest_date     = min(date),
    last_backtest_date      = max(date),
    mean_var_loss           = mean(var_loss, na.rm = TRUE),
    median_var_loss         = stats::median(var_loss, na.rm = TRUE),
    max_var_loss            = max(var_loss, na.rm = TRUE),
    mean_loss               = mean(loss, na.rm = TRUE),
    max_loss                = max(loss, na.rm = TRUE),
    .groups                 = "drop"
  ) |>
  dplyr::arrange(symbol, confidence_level,
                 factor(model, levels = model_levels))

zero_or_full_violations <- summary_tbl |>
  dplyr::filter(actual_violations == 0 | actual_violations == n_backtest)
if (nrow(zero_or_full_violations) > 0) {
  for (j in seq_len(nrow(zero_or_full_violations))) {
    warning(
      "Model '", zero_or_full_violations$model[j],
      "' for '", zero_or_full_violations$symbol[j],
      "' at confidence_level = ", zero_or_full_violations$confidence_level[j],
      " has ", zero_or_full_violations$actual_violations[j],
      " violations out of ", zero_or_full_violations$n_backtest[j],
      "; test interpretation may be unstable.",
      call. = FALSE
    )
  }
}

summary_paths <- write_csv_and_rds(
  summary_tbl,
  base_path = "outputs/tables/var_backtesting_summary"
)

# Kupiec unconditional coverage test --------------------------------------
kupiec_rows <- summary_tbl |>
  dplyr::select(symbol, asset, model, confidence_level, alpha,
                n_backtest, actual_violations,
                expected_violations, violation_ratio) |>
  dplyr::rowwise() |>
  dplyr::mutate(
    kupiec_res = list(safe_kupiec_test(
      n_backtest    = n_backtest,
      n_violations  = actual_violations,
      alpha         = alpha
    ))
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    kupiec_lr_uc       = purrr::map_dbl(kupiec_res, "lr"),
    kupiec_p_value     = purrr::map_dbl(kupiec_res, "p_value"),
    kupiec_reject_5pct = !is.na(kupiec_p_value) & kupiec_p_value < 0.05
  ) |>
  dplyr::select(symbol, asset, model, confidence_level, alpha,
                n_backtest, actual_violations,
                expected_violations, violation_ratio,
                kupiec_lr_uc, kupiec_p_value, kupiec_reject_5pct) |>
  dplyr::arrange(symbol, confidence_level,
                 factor(model, levels = model_levels))

kupiec_paths <- write_csv_and_rds(
  kupiec_rows,
  base_path = "outputs/tables/kupiec_uc_test"
)

# Christoffersen independence test -----------------------------------------
christoffersen_rows <- backtest_long |>
  dplyr::arrange(symbol, model, confidence_level, date) |>
  dplyr::group_by(symbol, asset, model, confidence_level, alpha) |>
  dplyr::summarise(
    n_backtest = dplyr::n(),
    ci_res     = list(safe_christoffersen_independence_test(violation)),
    .groups    = "drop"
  ) |>
  dplyr::mutate(
    n00                       = purrr::map_int(ci_res, ~ as.integer(.x$n00 %||% NA_integer_)),
    n01                       = purrr::map_int(ci_res, ~ as.integer(.x$n01 %||% NA_integer_)),
    n10                       = purrr::map_int(ci_res, ~ as.integer(.x$n10 %||% NA_integer_)),
    n11                       = purrr::map_int(ci_res, ~ as.integer(.x$n11 %||% NA_integer_)),
    pi01                      = purrr::map_dbl(ci_res, ~ .x$pi01 %||% NA_real_),
    pi11                      = purrr::map_dbl(ci_res, ~ .x$pi11 %||% NA_real_),
    pi                        = purrr::map_dbl(ci_res, ~ .x$pi   %||% NA_real_),
    christoffersen_lr_ind     = purrr::map_dbl(ci_res, ~ .x$lr   %||% NA_real_),
    christoffersen_p_value    = purrr::map_dbl(ci_res, ~ .x$p_value %||% NA_real_),
    christoffersen_reject_5pct = !is.na(christoffersen_p_value) &
                                  christoffersen_p_value < 0.05
  ) |>
  dplyr::select(symbol, asset, model, confidence_level, alpha, n_backtest,
                n00, n01, n10, n11, pi01, pi11, pi,
                christoffersen_lr_ind, christoffersen_p_value,
                christoffersen_reject_5pct) |>
  dplyr::arrange(symbol, confidence_level,
                 factor(model, levels = model_levels))

christoffersen_paths <- write_csv_and_rds(
  christoffersen_rows,
  base_path = "outputs/tables/christoffersen_independence_test"
)

# Model comparison table ---------------------------------------------------
comparison_tbl <- summary_tbl |>
  dplyr::select(symbol, asset, model, confidence_level, alpha,
                n_backtest, expected_violations, actual_violations,
                violation_rate, violation_ratio,
                mean_var_loss, max_var_loss) |>
  dplyr::left_join(
    kupiec_rows |>
      dplyr::select(symbol, asset, model, confidence_level,
                    kupiec_lr_uc, kupiec_p_value, kupiec_reject_5pct),
    by = c("symbol", "asset", "model", "confidence_level")
  ) |>
  dplyr::left_join(
    christoffersen_rows |>
      dplyr::select(symbol, asset, model, confidence_level,
                    christoffersen_lr_ind, christoffersen_p_value,
                    christoffersen_reject_5pct),
    by = c("symbol", "asset", "model", "confidence_level")
  ) |>
  dplyr::group_by(symbol, asset, confidence_level) |>
  dplyr::arrange(
    abs(violation_ratio - 1),
    dplyr::desc(kupiec_p_value),
    dplyr::desc(christoffersen_p_value),
    .by_group = TRUE
  ) |>
  dplyr::mutate(model_rank = dplyr::row_number()) |>
  dplyr::ungroup() |>
  dplyr::select(
    symbol, asset, model, confidence_level, alpha,
    n_backtest, expected_violations, actual_violations,
    violation_rate, violation_ratio,
    kupiec_lr_uc, kupiec_p_value, kupiec_reject_5pct,
    christoffersen_lr_ind, christoffersen_p_value,
    christoffersen_reject_5pct,
    mean_var_loss, max_var_loss, model_rank
  ) |>
  dplyr::arrange(symbol, confidence_level, model_rank)

comparison_paths <- write_csv_and_rds(
  comparison_tbl,
  base_path = "outputs/tables/var_backtesting_model_comparison"
)

# Violation dates table ---------------------------------------------------
violation_dates <- backtest_long |>
  dplyr::filter(violation) |>
  dplyr::mutate(exceedance_amount = loss - var_loss) |>
  dplyr::select(date, symbol, asset, model, confidence_level,
                loss, var_loss, exceedance_amount) |>
  dplyr::arrange(symbol, model, confidence_level, date)

violation_paths <- write_csv_and_rds(
  violation_dates,
  base_path = "outputs/tables/var_violation_dates"
)

# Figures ------------------------------------------------------------------
model_palette <- c(
  "Historical" = "#1f77b4",
  "Normal"     = "#2ca02c",
  "GARCH"      = "#ff7f0e",
  "GARCH-EVT"  = "#d62728"
)

base_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold"),
    strip.text       = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position  = "bottom"
  )

backtest_plot <- backtest_long |>
  dplyr::mutate(
    model            = factor(model, levels = model_levels),
    confidence_label = paste0(format(100 * confidence_level), "% conf.")
  )

# (a) VaR exceedance chart at 99% (panel-dense at full faceting; 99%
# only is used to keep the chart readable; recorded in the script summary).
exceed_99 <- backtest_plot |>
  dplyr::filter(confidence_level == 0.99)

exceed_violations_99 <- exceed_99 |> dplyr::filter(violation)

p_exceed <- ggplot2::ggplot(
  exceed_99,
  ggplot2::aes(x = date, y = loss)
) +
  ggplot2::geom_segment(
    ggplot2::aes(xend = date, yend = 0),
    colour = "grey80", linewidth = 0.2
  ) +
  ggplot2::geom_line(
    ggplot2::aes(y = var_loss, colour = model),
    linewidth = 0.4
  ) +
  ggplot2::geom_point(
    data = exceed_violations_99,
    ggplot2::aes(x = date, y = loss),
    colour = "firebrick", size = 0.8
  ) +
  ggplot2::scale_colour_manual(values = model_palette) +
  ggplot2::facet_grid(asset ~ model, scales = "free_y") +
  ggplot2::labs(
    x = "Date",
    y = "Daily loss",
    colour = NULL,
    title = "99% VaR exceedances by model and asset",
    subtitle = paste0(
      "Coloured line: model VaR; red point: violation (loss > VaR). ",
      "Backtest window = ", backtest_window, "."
    )
  ) +
  base_theme

save_plot_png(
  p_exceed,
  "outputs/figures/var_exceedance_chart.png",
  width = 12, height = 8
)

# (b) Violation ratio comparison
p_ratio <- summary_tbl |>
  dplyr::mutate(
    model            = factor(model, levels = model_levels),
    confidence_label = paste0(format(100 * confidence_level), "% conf.")
  ) |>
  ggplot2::ggplot(ggplot2::aes(x = model, y = violation_ratio, fill = model)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_text(
    ggplot2::aes(label = sprintf("%.2f", violation_ratio)),
    vjust = -0.3, size = 3
  ) +
  ggplot2::scale_fill_manual(values = model_palette, guide = "none") +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = NULL,
    y = "Violation ratio  (actual / expected)",
    title = "VaR violation ratio by model, asset, and confidence level",
    subtitle = "Dashed line: 1.00 (perfect coverage)"
  ) +
  base_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))

save_plot_png(
  p_ratio,
  "outputs/figures/var_violation_ratio_comparison.png",
  width = 11, height = 9
)

# (c) Kupiec p-value comparison
p_kupiec <- kupiec_rows |>
  dplyr::mutate(
    model            = factor(model, levels = model_levels),
    confidence_label = paste0(format(100 * confidence_level), "% conf.")
  ) |>
  ggplot2::ggplot(ggplot2::aes(x = model, y = kupiec_p_value, fill = model)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_text(
    ggplot2::aes(label = ifelse(is.na(kupiec_p_value),
                                "NA", sprintf("%.3f", kupiec_p_value))),
    vjust = -0.3, size = 3
  ) +
  ggplot2::scale_fill_manual(values = model_palette, guide = "none") +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = NULL,
    y = "Kupiec UC p-value",
    title = "Kupiec unconditional-coverage p-value by model",
    subtitle = "Dashed line: 0.05 reject threshold (above the line = not rejected)"
  ) +
  base_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))

save_plot_png(
  p_kupiec,
  "outputs/figures/kupiec_p_value_comparison.png",
  width = 11, height = 9
)

# (d) Christoffersen p-value comparison
p_chris <- christoffersen_rows |>
  dplyr::mutate(
    model            = factor(model, levels = model_levels),
    confidence_label = paste0(format(100 * confidence_level), "% conf.")
  ) |>
  ggplot2::ggplot(ggplot2::aes(x = model, y = christoffersen_p_value, fill = model)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_text(
    ggplot2::aes(label = ifelse(is.na(christoffersen_p_value),
                                "NA", sprintf("%.3f", christoffersen_p_value))),
    vjust = -0.3, size = 3
  ) +
  ggplot2::scale_fill_manual(values = model_palette, guide = "none") +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = NULL,
    y = "Christoffersen independence p-value",
    title = "Christoffersen independence-test p-value by model",
    subtitle = "Dashed line: 0.05 reject threshold (above the line = not rejected)"
  ) +
  base_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))

save_plot_png(
  p_chris,
  "outputs/figures/christoffersen_p_value_comparison.png",
  width = 11, height = 9
)

# (e) Rolling VaR comparison
p_rolling <- ggplot2::ggplot(
  backtest_plot,
  ggplot2::aes(x = date, y = var_loss, colour = model)
) +
  ggplot2::geom_line(linewidth = 0.35) +
  ggplot2::scale_colour_manual(values = model_palette) +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = "Date",
    y = "VaR (positive loss)",
    colour = NULL,
    title = "Rolling / date-specific VaR series by model",
    subtitle = paste0("Backtest window = ", backtest_window,
                      " (Historical & Normal only)")
  ) +
  base_theme

save_plot_png(
  p_rolling,
  "outputs/figures/rolling_var_comparison.png",
  width = 12, height = 8
)

# Console summary ---------------------------------------------------------
table_paths <- c(
  series_paths$csv,         series_paths$rds,
  summary_paths$csv,        summary_paths$rds,
  kupiec_paths$csv,         kupiec_paths$rds,
  christoffersen_paths$csv, christoffersen_paths$rds,
  comparison_paths$csv,     comparison_paths$rds,
  violation_paths$csv,      violation_paths$rds
)
figure_paths <- c(
  "outputs/figures/var_exceedance_chart.png",
  "outputs/figures/var_violation_ratio_comparison.png",
  "outputs/figures/kupiec_p_value_comparison.png",
  "outputs/figures/christoffersen_p_value_comparison.png",
  "outputs/figures/rolling_var_comparison.png"
)

cat("\n--- VaR Backtesting Summary -------------------------------\n")
cat("Inputs:\n")
cat("  returns          : ", returns_path_in, " (", nrow(returns_raw), " rows)\n", sep = "")
cat("  GARCH outputs    : ", garch_path_in,   " (", nrow(garch_raw),   " rows)\n", sep = "")
cat("  EVT parameters   : ", evt_path_in,     " (", nrow(evt_raw),     " rows)\n", sep = "")
cat("Backtest window    : ", backtest_window, "\n", sep = "")
cat("Confidence levels  : ", paste(confidence_levels, collapse = ", "), "\n", sep = "")
cat("Models             : ", paste(model_levels, collapse = ", "), "\n", sep = "")
cat("Symbols processed  : ",
    paste(sort(unique(backtest_long$symbol)), collapse = ", "), "\n", sep = "")
cat("Backtest rows      : ", nrow(backtest_long), " (long format)\n", sep = "")
cat("Violation rows     : ", nrow(violation_dates), "\n", sep = "")

cat("\nTables / data files written:\n")
for (p in table_paths) cat("  - ", p, "\n", sep = "")
cat("\nFigures written:\n")
for (p in figure_paths) cat("  - ", p, "\n", sep = "")
cat("\nNote: var_exceedance_chart.png renders the 99% confidence level only ",
    "for readability (3 assets x 4 models = 12 panels).\n", sep = "")

cat("\nModel comparison (ranked by violation_ratio closest to 1):\n")
print(comparison_tbl |>
        dplyr::select(symbol, model, confidence_level,
                      n_backtest, actual_violations, violation_ratio,
                      kupiec_p_value, christoffersen_p_value, model_rank))

warning_msgs <- character(0)
if (ret_non_finite > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(ret_non_finite, " non-finite return row(s) removed."))
}
if (garch_non_finite > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(garch_non_finite, " non-finite / non-positive GARCH row(s) removed."))
}
if (nrow(ret_dup_rows) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(nrow(ret_dup_rows), " duplicated return date-symbol row(s)."))
}
if (nrow(garch_dup_rows) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(nrow(garch_dup_rows), " duplicated GARCH date-symbol row(s)."))
}
if (nrow(ret_low_obs) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("Short series for: ",
           paste(ret_low_obs$symbol, collapse = ", "), "."))
}
if (nrow(evt_non_ok) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("EVT not OK for: ",
           paste(evt_non_ok$symbol, collapse = ", "), "."))
}
if (nrow(evt_bad_scale) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("Bad EVT scale for: ",
           paste(evt_bad_scale$symbol, collapse = ", "), "."))
}
if (nrow(evt_below_thr_symbols) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("GARCH-EVT skipped (",
           nrow(evt_below_thr_symbols),
           " asset x confidence-level combo(s))."))
}
if (nrow(negative_var) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(nrow(negative_var), " negative VaR estimate(s)."))
}
if (nrow(zero_or_full_violations) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(nrow(zero_or_full_violations),
           " model x asset combo(s) with 0 or all-day violations."))
}
if (length(warning_msgs) > 0) {
  cat("\nWarnings:\n")
  for (m in warning_msgs) cat("  - ", m, "\n", sep = "")
} else {
  cat("\nNo warnings.\n")
}
cat("-----------------------------------------------------------\n")

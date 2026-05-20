# ----------------------------------------------------------------------------
# 03_tail_diagnostics.R
#
# Purpose:
#   Exploratory diagnostics of daily log returns for each asset, focusing on
#   stylised facts that motivate the GARCH-EVT framework used downstream:
#     - heavy / asymmetric tails (skewness, excess kurtosis, Jarque-Bera)
#     - volatility clustering (ACF of squared returns, ARCH-LM)
#     - non-Gaussianity (density vs Normal, Normal Q-Q)
#     - time-varying volatility (60-day rolling sigma, annualised)
#     - downside extremes (top losses, threshold-highlighted loss plot)
#
# Expected inputs (whichever exists first; RDS preferred):
#   - data/processed/returns_daily.rds
#   - data/processed/returns_daily.csv
#   with columns: date, symbol, asset, adjusted, log_return, loss.
#
# Expected outputs:
#   Tables:
#     - outputs/tables/tail_diagnostics.{csv,rds}
#     - outputs/tables/extreme_loss_observations.{csv,rds}
#   Processed data:
#     - data/processed/rolling_volatility_60d.{csv,rds}
#   Figures (all PNG, under outputs/figures/):
#     - returns_time_series.png
#     - return_density_vs_normal.png
#     - return_qq_normal.png
#     - rolling_volatility_60d.png
#     - extreme_losses.png
#     - acf_returns.png
#     - acf_squared_returns.png
#
# Notes:
#   - Return-side diagnostics use `log_return`; loss-side diagnostics use
#     `loss = -log_return` (positive loss = downside move).
#   - Run from the project root (e.g. `Rscript R/03_tail_diagnostics.R`).
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(janitor)
  library(PerformanceAnalytics)
  library(tseries)
  library(FinTS)
  library(ggplot2)
  library(patchwork)
  library(zoo)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

ensure_dir(c(
  "data/processed",
  "outputs/figures",
  "outputs/tables"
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

# Per-asset observation counts; warn on low samples.
obs_counts <- returns |>
  dplyr::count(symbol, name = "n_obs") |>
  dplyr::arrange(symbol)

low_obs <- dplyr::filter(obs_counts, n_obs < 1000)
if (nrow(low_obs) > 0) {
  for (j in seq_len(nrow(low_obs))) {
    warning(
      "Symbol '", low_obs$symbol[j], "' has only ", low_obs$n_obs[j],
      " valid returns (< 1000); diagnostics may be unstable.",
      call. = FALSE
    )
  }
}

# Tail diagnostics table ----------------------------------------------------
# One row per (symbol, asset). Test statistics use safe_* wrappers so that a
# failure for one asset does not abort the whole pipeline.
diagnostics_tbl <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::summarise(
    start_date      = min(date),
    end_date        = max(date),
    n_obs           = dplyr::n(),
    mean_return     = mean(log_return),
    median_return   = stats::median(log_return),
    sd_return       = stats::sd(log_return),
    min_return      = min(log_return),
    max_return      = max(log_return),
    skewness        = safe_skewness(log_return),
    excess_kurtosis = safe_kurtosis(log_return),
    mean_loss       = mean(loss),
    median_loss     = stats::median(loss),
    sd_loss         = stats::sd(loss),
    max_loss        = max(loss),
    q01_return      = stats::quantile(log_return, 0.01, names = FALSE),
    q05_return      = stats::quantile(log_return, 0.05, names = FALSE),
    q95_loss        = stats::quantile(loss, 0.95, names = FALSE),
    q99_loss        = stats::quantile(loss, 0.99, names = FALSE),
    jb_res          = list(safe_jarque_bera(log_return)),
    arch_res        = list(safe_arch_test(log_return, lags = 12)),
    .groups         = "drop"
  ) |>
  dplyr::mutate(
    jarque_bera_statistic = purrr::map_dbl(jb_res,   "statistic"),
    jarque_bera_p_value   = purrr::map_dbl(jb_res,   "p_value"),
    arch_lm_statistic     = purrr::map_dbl(arch_res, "statistic"),
    arch_lm_p_value       = purrr::map_dbl(arch_res, "p_value")
  ) |>
  dplyr::select(-jb_res, -arch_res) |>
  dplyr::arrange(symbol)

if (nrow(diagnostics_tbl) == 0) {
  stop("Diagnostics table is empty.", call. = FALSE)
}

diagnostics_paths <- write_csv_and_rds(
  diagnostics_tbl,
  base_path = "outputs/tables/tail_diagnostics"
)

# Extreme losses table (top 10 per asset) -----------------------------------
extreme_losses_tbl <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::arrange(dplyr::desc(loss), .by_group = TRUE) |>
  dplyr::mutate(loss_rank = dplyr::row_number()) |>
  dplyr::filter(loss_rank <= 10) |>
  dplyr::ungroup() |>
  dplyr::select(date, symbol, asset, log_return, loss, adjusted, loss_rank) |>
  dplyr::arrange(symbol, loss_rank)

extreme_paths <- write_csv_and_rds(
  extreme_losses_tbl,
  base_path = "outputs/tables/extreme_loss_observations"
)

# Rolling volatility (60-day, annualised) -----------------------------------
roll_window <- 60L

rolling_volatility <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::arrange(date, .by_group = TRUE) |>
  dplyr::mutate(
    rolling_volatility_60d = zoo::rollapplyr(
      data = log_return,
      width = roll_window,
      FUN = stats::sd,
      fill = NA_real_
    ),
    rolling_volatility_60d_annualised = rolling_volatility_60d * sqrt(252)
  ) |>
  dplyr::ungroup() |>
  dplyr::select(
    date, symbol, asset,
    rolling_volatility_60d,
    rolling_volatility_60d_annualised
  )

# Warn for any asset with no valid rolling-vol observation (sample < window).
rolling_availability <- rolling_volatility |>
  dplyr::group_by(symbol, asset) |>
  dplyr::summarise(
    n_non_na = sum(!is.na(rolling_volatility_60d)),
    .groups  = "drop"
  )

low_rolling <- dplyr::filter(rolling_availability, n_non_na == 0)
if (nrow(low_rolling) > 0) {
  for (j in seq_len(nrow(low_rolling))) {
    warning(
      "Rolling volatility could not be computed for '",
      low_rolling$symbol[j],
      "' (insufficient observations for a 60-day window).",
      call. = FALSE
    )
  }
}

rolling_paths <- write_csv_and_rds(
  rolling_volatility,
  base_path = "data/processed/rolling_volatility_60d"
)

# Figures -------------------------------------------------------------------

base_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    plot.title    = ggplot2::element_text(face = "bold"),
    strip.text    = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  )

# (a) Returns time series: one row per asset.
p_returns_ts <- ggplot2::ggplot(returns, ggplot2::aes(x = date, y = log_return)) +
  ggplot2::geom_line(linewidth = 0.3, colour = "steelblue") +
  ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = "Date",
    y = "Log return",
    title = "Daily log returns by asset"
  ) +
  base_theme

save_plot_png(
  p_returns_ts,
  "outputs/figures/returns_time_series.png",
  width = 10, height = 7
)

# (b) Return density vs. Normal: per-asset Normal overlay using each
#     asset's sample mean and standard deviation.
normal_overlay <- diagnostics_tbl |>
  dplyr::select(symbol, asset, mean_return, sd_return) |>
  dplyr::left_join(
    returns |>
      dplyr::group_by(symbol, asset) |>
      dplyr::summarise(
        lo = min(log_return),
        hi = max(log_return),
        .groups = "drop"
      ),
    by = c("symbol", "asset")
  ) |>
  dplyr::mutate(
    grid = purrr::pmap(
      list(lo, hi, mean_return, sd_return),
      function(lo, hi, mu, sigma) {
        x <- seq(lo, hi, length.out = 400)
        tibble::tibble(x = x, density = stats::dnorm(x, mean = mu, sd = sigma))
      }
    )
  ) |>
  dplyr::select(symbol, asset, grid) |>
  tidyr::unnest(grid)

p_density <- ggplot2::ggplot(returns, ggplot2::aes(x = log_return)) +
  ggplot2::geom_density(fill = "steelblue", alpha = 0.35, colour = NA) +
  ggplot2::geom_line(
    data = normal_overlay,
    ggplot2::aes(x = x, y = density),
    colour = "firebrick", linewidth = 0.7
  ) +
  ggplot2::facet_wrap(~ asset, scales = "free") +
  ggplot2::labs(
    x = "Log return",
    y = "Density",
    title = "Empirical return density vs. Normal",
    subtitle = "Blue: empirical kernel density; red: Normal with sample mean / sd"
  ) +
  base_theme

save_plot_png(
  p_density,
  "outputs/figures/return_density_vs_normal.png",
  width = 11, height = 5
)

# (c) Normal Q-Q plot: facet per asset.
p_qq <- ggplot2::ggplot(returns, ggplot2::aes(sample = log_return)) +
  ggplot2::stat_qq(size = 0.6, alpha = 0.5, colour = "steelblue") +
  ggplot2::stat_qq_line(colour = "firebrick") +
  ggplot2::facet_wrap(~ asset, scales = "free") +
  ggplot2::labs(
    x = "Theoretical Normal quantiles",
    y = "Sample quantiles",
    title = "Normal Q-Q plot of daily log returns"
  ) +
  base_theme

save_plot_png(
  p_qq,
  "outputs/figures/return_qq_normal.png",
  width = 11, height = 5
)

# (d) Rolling volatility (annualised).
rolling_plot_data <- rolling_volatility |>
  dplyr::filter(!is.na(rolling_volatility_60d_annualised))

p_rolling <- ggplot2::ggplot(
  rolling_plot_data,
  ggplot2::aes(x = date, y = rolling_volatility_60d_annualised)
) +
  ggplot2::geom_line(colour = "darkorange", linewidth = 0.4) +
  ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = "Date",
    y = expression(sigma[60] %*% sqrt(252)),
    title = "Annualised 60-day rolling volatility",
    subtitle = "Window: 60 trading days, annualised by sqrt(252)"
  ) +
  base_theme

save_plot_png(
  p_rolling,
  "outputs/figures/rolling_volatility_60d.png",
  width = 10, height = 7
)

# (e) Extreme losses: highlight observations above the 95th-percentile
#     loss threshold for each asset.
loss_thresholds <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::summarise(
    q95 = stats::quantile(loss, 0.95, names = FALSE),
    .groups = "drop"
  )

losses_marked <- returns |>
  dplyr::left_join(loss_thresholds, by = c("symbol", "asset")) |>
  dplyr::mutate(is_extreme = loss > q95)

extreme_points <- dplyr::filter(losses_marked, is_extreme)

p_extreme <- ggplot2::ggplot(losses_marked, ggplot2::aes(x = date, y = loss)) +
  ggplot2::geom_segment(
    ggplot2::aes(xend = date, yend = 0),
    colour = "grey75", linewidth = 0.25
  ) +
  ggplot2::geom_point(
    data = extreme_points,
    ggplot2::aes(x = date, y = loss),
    colour = "firebrick", size = 0.9
  ) +
  ggplot2::geom_hline(
    data = loss_thresholds,
    ggplot2::aes(yintercept = q95),
    colour = "firebrick", linetype = "dashed"
  ) +
  ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = "Date",
    y = "Daily loss (-log return)",
    title = "Daily losses with 95th-percentile threshold highlighted"
  ) +
  base_theme

save_plot_png(
  p_extreme,
  "outputs/figures/extreme_losses.png",
  width = 10, height = 7
)

# (f) ACF of returns and (g) ACF of squared returns ------------------------
#
# Build tidy ACF tables per asset, then plot with a shared geom. White-noise
# 95% confidence bands at +/- 1.96 / sqrt(n) per asset, drawn from a
# one-row-per-facet dataset so each facet gets exactly one pair of lines.

acf_returns_tbl <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::group_modify(~ {
    ac <- stats::acf(.x$log_return, lag.max = 30, plot = FALSE)
    tibble::tibble(
      lag = as.integer(ac$lag[, , 1]),
      acf = as.numeric(ac$acf[, , 1])
    )
  }) |>
  dplyr::ungroup() |>
  dplyr::filter(lag > 0L)

acf_sq_tbl <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::group_modify(~ {
    ac <- stats::acf(.x$log_return^2, lag.max = 30, plot = FALSE)
    tibble::tibble(
      lag = as.integer(ac$lag[, , 1]),
      acf = as.numeric(ac$acf[, , 1])
    )
  }) |>
  dplyr::ungroup() |>
  dplyr::filter(lag > 0L)

ci_bands <- obs_counts |>
  dplyr::left_join(
    dplyr::distinct(returns, symbol, asset),
    by = "symbol"
  ) |>
  dplyr::mutate(ci = 1.96 / sqrt(n_obs))

plot_acf <- function(data, title) {
  ggplot2::ggplot(data, ggplot2::aes(x = lag, y = acf)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_hline(
      data = ci_bands,
      ggplot2::aes(yintercept =  ci),
      linetype = "dashed", colour = "steelblue"
    ) +
    ggplot2::geom_hline(
      data = ci_bands,
      ggplot2::aes(yintercept = -ci),
      linetype = "dashed", colour = "steelblue"
    ) +
    ggplot2::geom_segment(ggplot2::aes(xend = lag, yend = 0)) +
    ggplot2::geom_point(size = 1.2) +
    ggplot2::facet_wrap(~ asset, ncol = 1) +
    ggplot2::labs(
      x = "Lag (trading days)",
      y = "Autocorrelation",
      title = title,
      subtitle = "Dashed lines: +/- 1.96 / sqrt(n) white-noise bands"
    ) +
    base_theme
}

p_acf_returns <- plot_acf(
  acf_returns_tbl,
  "ACF of daily log returns (lags 1-30)"
)
save_plot_png(
  p_acf_returns,
  "outputs/figures/acf_returns.png",
  width = 9, height = 8
)

p_acf_sq <- plot_acf(
  acf_sq_tbl,
  "ACF of squared daily log returns (lags 1-30)"
)
save_plot_png(
  p_acf_sq,
  "outputs/figures/acf_squared_returns.png",
  width = 9, height = 8
)

# Console summary -----------------------------------------------------------
figure_paths <- c(
  "outputs/figures/returns_time_series.png",
  "outputs/figures/return_density_vs_normal.png",
  "outputs/figures/return_qq_normal.png",
  "outputs/figures/rolling_volatility_60d.png",
  "outputs/figures/extreme_losses.png",
  "outputs/figures/acf_returns.png",
  "outputs/figures/acf_squared_returns.png"
)

table_paths <- c(
  diagnostics_paths$csv, diagnostics_paths$rds,
  extreme_paths$csv,     extreme_paths$rds,
  rolling_paths$csv,     rolling_paths$rds
)

cat("\n--- Tail Diagnostics Summary -------------------------------\n")
cat("Input file        : ", input_path, "\n", sep = "")
cat("Return rows read  : ", nrow(returns_raw), "\n", sep = "")
cat("Valid rows used   : ", nrow(returns), "\n", sep = "")
cat("Symbols processed : ",
    paste(sort(unique(returns$symbol)), collapse = ", "),
    "\n", sep = "")
cat("Date range        : ",
    format(min(returns$date)), " to ", format(max(returns$date)),
    "\n", sep = "")

cat("\nTables written:\n")
for (p in table_paths) cat("  - ", p, "\n", sep = "")

cat("\nFigures written:\n")
for (p in figure_paths) cat("  - ", p, "\n", sep = "")

cat("\nObservations per symbol:\n")
print(obs_counts)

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
if (nrow(low_rolling) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Rolling volatility unavailable for: ",
           paste(low_rolling$symbol, collapse = ", "), ".")
  )
}
if (length(warning_msgs) > 0) {
  cat("\nWarnings:\n")
  for (m in warning_msgs) cat("  - ", m, "\n", sep = "")
} else {
  cat("\nNo warnings.\n")
}
cat("------------------------------------------------------------\n")

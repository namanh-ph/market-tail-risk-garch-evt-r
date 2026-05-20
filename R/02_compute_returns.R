# ----------------------------------------------------------------------------
# 02_compute_returns.R
#
# Purpose:
#   Construct daily log returns from the adjusted close prices produced by
#   01_download_prices.R. The output is a tidy per-asset return series and a
#   compact summary table, used as input by the diagnostics, GARCH, and EVT
#   stages of the workflow.
#
# Expected inputs (whichever exists first; RDS preferred):
#   - data/raw/prices_adjusted_daily.rds
#   - data/raw/prices_adjusted_daily.csv
#   with columns: date, symbol, asset, adjusted.
#
# Expected outputs:
#   - data/processed/returns_daily.csv
#   - data/processed/returns_daily.rds
#       columns: date, symbol, asset, adjusted, log_return, loss
#   - outputs/tables/returns_summary.csv
#   - outputs/tables/returns_summary.rds
#       one row per asset with start/end dates, observation counts, and
#       return / loss statistics.
#
# Notes:
#   - Log returns are time-additive and align with downstream GARCH and EVT
#     distributional assumptions.
#   - `loss = -log_return` so that *positive* loss values denote downside
#     moves, which is the convention used by the EVT POT stage.
#   - Run from the project root (e.g. `Rscript R/02_compute_returns.R`).
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(janitor)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

ensure_dir(c(
  "data/processed",
  "outputs/tables"
))

# Read input ----------------------------------------------------------------
input <- safe_read_rds_or_csv(
  rds_path = "data/raw/prices_adjusted_daily.rds",
  csv_path = "data/raw/prices_adjusted_daily.csv"
)
prices_raw <- input$data
input_path <- input$path

message("Read ", nrow(prices_raw), " price rows from: ", input_path)

# Validate input columns ----------------------------------------------------
check_required_columns(prices_raw, c("date", "symbol", "asset", "adjusted"))

# Coerce types and clean ----------------------------------------------------
# Defensive coercion: when reading from CSV the columns are usually correct
# but readr can occasionally guess wrong on small samples. RDS preserves
# types exactly. Either way these casts are safe no-ops when correct.
prices_clean <- prices_raw |>
  dplyr::mutate(
    date     = as.Date(date),
    adjusted = suppressWarnings(as.numeric(adjusted))
  ) |>
  dplyr::filter(
    !is.na(date),
    !is.na(adjusted),
    is.finite(adjusted),
    adjusted > 0
  ) |>
  dplyr::arrange(symbol, date)

# Warn on duplicated date-symbol rows. We surface rather than silently dedupe
# so that downstream users can investigate (e.g. Yahoo occasionally returns
# duplicate rows around index reconstitution events).
dup_rows <- prices_clean |>
  dplyr::count(date, symbol) |>
  dplyr::filter(n > 1)

if (nrow(dup_rows) > 0) {
  warning(
    "Found ", nrow(dup_rows),
    " duplicated date-symbol row(s) in the price input.",
    call. = FALSE
  )
}

# Per-symbol price counts (used for the missing_return_count diagnostic).
n_prices_per_symbol <- prices_clean |>
  dplyr::count(symbol, asset, name = "n_prices")

# Compute log returns -------------------------------------------------------
# r_t = log(P_t) - log(P_{t-1}) computed within each symbol so that lags do
# not bleed across assets. The first row per symbol gets NA and is removed.
returns_with_lag <- prices_clean |>
  dplyr::group_by(symbol, asset) |>
  dplyr::arrange(date, .by_group = TRUE) |>
  dplyr::mutate(log_return = log(adjusted) - log(dplyr::lag(adjusted))) |>
  dplyr::ungroup()

# Identify non-finite log returns (NaN / Inf). These should not occur after
# the positive-price filter above, but we belt-and-brace it.
non_finite_count <- returns_with_lag |>
  dplyr::filter(!is.na(log_return) & !is.finite(log_return)) |>
  nrow()

if (non_finite_count > 0) {
  warning(
    "Detected ", non_finite_count,
    " non-finite log returns; removing them before downstream use.",
    call. = FALSE
  )
}

# Final returns dataset -----------------------------------------------------
returns <- returns_with_lag |>
  dplyr::filter(!is.na(log_return), is.finite(log_return)) |>
  dplyr::mutate(loss = -log_return) |>
  dplyr::select(date, symbol, asset, adjusted, log_return, loss) |>
  dplyr::arrange(symbol, date) |>
  janitor::clean_names()

# Validation ----------------------------------------------------------------
if (nrow(returns) == 0) {
  stop(
    "Final returns dataset is empty after cleaning.",
    call. = FALSE
  )
}

check_required_columns(
  returns,
  c("date", "symbol", "asset", "adjusted", "log_return", "loss")
)

stopifnot(
  "`log_return` must be numeric" = is.numeric(returns$log_return),
  "`loss` must be numeric"       = is.numeric(returns$loss)
)

returns_per_symbol <- returns |>
  dplyr::count(symbol, name = "n_returns") |>
  dplyr::arrange(symbol)

low_obs <- dplyr::filter(returns_per_symbol, n_returns < 1000)
if (nrow(low_obs) > 0) {
  for (j in seq_len(nrow(low_obs))) {
    warning(
      "Symbol '", low_obs$symbol[j], "' has only ",
      low_obs$n_returns[j],
      " returns (< 1000); downstream models may be unstable.",
      call. = FALSE
    )
  }
}

# Persist returns -----------------------------------------------------------
returns_paths <- write_csv_and_rds(
  returns,
  base_path = "data/processed/returns_daily"
)

# Asset-level summary table -------------------------------------------------
summary_tbl <- returns |>
  dplyr::group_by(symbol, asset) |>
  dplyr::summarise(
    start_date  = min(date),
    end_date    = max(date),
    n_returns   = dplyr::n(),
    mean_return = mean(log_return),
    sd_return   = stats::sd(log_return),
    min_return  = min(log_return),
    max_return  = max(log_return),
    mean_loss   = mean(loss),
    max_loss    = max(loss),
    .groups     = "drop"
  ) |>
  dplyr::left_join(n_prices_per_symbol, by = c("symbol", "asset")) |>
  dplyr::mutate(missing_return_count = n_prices - n_returns) |>
  dplyr::select(
    symbol, asset,
    start_date, end_date,
    n_prices, n_returns,
    mean_return, sd_return, min_return, max_return,
    mean_loss, max_loss,
    missing_return_count
  ) |>
  dplyr::arrange(symbol)

summary_paths <- write_csv_and_rds(
  summary_tbl,
  base_path = "outputs/tables/returns_summary"
)

# Console summary -----------------------------------------------------------
cat("\n--- Returns Construction Summary ---------------------------\n")
cat("Input file        : ", input_path, "\n", sep = "")
cat("Price rows read   : ", nrow(prices_raw), "\n", sep = "")
cat("Return rows out   : ", nrow(returns), "\n", sep = "")
cat("Symbols processed : ",
    paste(sort(unique(returns$symbol)), collapse = ", "),
    "\n", sep = "")
cat("Date range        : ",
    format(min(returns$date)), " to ", format(max(returns$date)),
    "\n", sep = "")
cat("Output CSV (rets) : ", returns_paths$csv, "\n", sep = "")
cat("Output RDS (rets) : ", returns_paths$rds, "\n", sep = "")
cat("Output CSV (summ) : ", summary_paths$csv, "\n", sep = "")
cat("Output RDS (summ) : ", summary_paths$rds, "\n", sep = "")

cat("\nReturn rows per symbol:\n")
print(returns_per_symbol)

warning_msgs <- character(0)
if (nrow(dup_rows) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0(nrow(dup_rows), " duplicated date-symbol row(s) detected in input.")
  )
}
if (non_finite_count > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0(non_finite_count, " non-finite log returns removed.")
  )
}
if (nrow(low_obs) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Assets with <1000 returns: ",
           paste(low_obs$symbol, collapse = ", "), ".")
  )
}
if (length(warning_msgs) > 0) {
  cat("\nWarnings:\n")
  for (m in warning_msgs) cat("  - ", m, "\n", sep = "")
} else {
  cat("\nNo warnings.\n")
}
cat("------------------------------------------------------------\n")

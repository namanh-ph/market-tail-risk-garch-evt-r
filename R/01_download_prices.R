# ----------------------------------------------------------------------------
# 01_download_prices.R
#
# Purpose:
#   Download daily historical price data from Yahoo Finance for the assets
#   used in the tail-risk study (ASX 200 index, Commonwealth Bank, BHP),
#   extract adjusted close prices, and persist a tidy long-format dataset to
#   data/raw/ as both CSV and RDS.
#
# Expected inputs:
#   - Network access to Yahoo Finance via quantmod::getSymbols().
#   - Tickers: "^AXJO" (ASX 200), "CBA.AX" (Commonwealth Bank), "BHP.AX" (BHP).
#
# Expected outputs:
#   - data/raw/prices_adjusted_daily.csv
#   - data/raw/prices_adjusted_daily.rds
#   Both files contain a long tibble with columns:
#     date    (Date)
#     symbol  (chr, Yahoo ticker)
#     asset   (chr, human-readable name)
#     adjusted (dbl, adjusted close price)
#
# Notes:
#   The script must be run from the project root (e.g. `Rscript R/01_download_prices.R`
#   or sourced inside RStudio with the .Rproj open). It does not implement
#   return construction or any downstream modelling.
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(quantmod)
  library(tidyverse)
  library(lubridate)
  library(janitor)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

# Ensure the standard output directories exist before any writes.
ensure_dir(c(
  "data/raw",
  "data/processed",
  "outputs/figures",
  "outputs/tables"
))

# Configuration -------------------------------------------------------------
symbols <- c("^AXJO", "CBA.AX", "BHP.AX")

asset_lookup <- tibble::tibble(
  symbol = c("^AXJO", "CBA.AX", "BHP.AX"),
  asset  = c("ASX 200", "Commonwealth Bank", "BHP")
)

# Fixed 10-calendar-year window: 2015-01-01 through 2024-12-31.
# Using a fixed end-date keeps the analysis reproducible across runs.
from <- as.Date("2015-01-01")
to   <- as.Date("2024-12-31")

message(
  "Downloading daily adjusted prices for ", length(symbols),
  " symbols from ", from, " to ", to, "."
)

# Download loop -------------------------------------------------------------
# Download each symbol independently so that a single failure does not abort
# the whole job. Adjusted close prices are extracted via quantmod::Ad() and
# converted to a tidy long-format tibble per symbol.

download_one <- function(sym, asset_name, from, to) {
  x <- quantmod::getSymbols(
    Symbols     = sym,
    src         = "yahoo",
    from        = from,
    to          = to,
    auto.assign = FALSE
  )
  ad <- quantmod::Ad(x)
  tibble::tibble(
    date     = as.Date(zoo::index(ad)),
    symbol   = sym,
    asset    = asset_name,
    adjusted = as.numeric(ad[, 1])
  )
}

results <- vector("list", nrow(asset_lookup))
failed  <- character(0)

for (i in seq_len(nrow(asset_lookup))) {
  sym        <- asset_lookup$symbol[i]
  asset_name <- asset_lookup$asset[i]

  message("  -> ", sym, " (", asset_name, ")")

  res <- tryCatch(
    download_one(sym, asset_name, from, to),
    error = function(e) {
      message("     FAILED: ", conditionMessage(e))
      NULL
    }
  )

  if (is.null(res) || nrow(res) == 0) {
    failed <- c(failed, sym)
  } else {
    results[[i]] <- res
  }
}

successful <- setdiff(asset_lookup$symbol, failed)

if (length(successful) == 0) {
  stop(
    "No symbols were successfully downloaded. ",
    "Check internet connectivity and Yahoo Finance availability.",
    call. = FALSE
  )
}

# Combine, clean, sort ------------------------------------------------------
prices <- dplyr::bind_rows(results) |>
  dplyr::filter(!is.na(adjusted)) |>
  dplyr::arrange(symbol, date) |>
  janitor::clean_names()

# Diagnostic warnings -------------------------------------------------------
# Flag duplicated date-symbol rows. Yahoo occasionally returns duplicates
# around index reconstitution dates; we surface them rather than silently
# dropping so the user can decide how to handle them downstream.
dup_rows <- prices |>
  dplyr::count(date, symbol) |>
  dplyr::filter(n > 1)

if (nrow(dup_rows) > 0) {
  warning(
    "Found ", nrow(dup_rows), " duplicated date-symbol pair(s) in the ",
    "downloaded data.",
    call. = FALSE
  )
}

# Flag any series that looks too short for stable GARCH / EVT estimation.
obs_per_symbol <- prices |>
  dplyr::count(symbol, name = "n_obs") |>
  dplyr::arrange(symbol)

low_obs <- dplyr::filter(obs_per_symbol, n_obs < 1000)
if (nrow(low_obs) > 0) {
  for (j in seq_len(nrow(low_obs))) {
    warning(
      "Symbol '", low_obs$symbol[j], "' has only ", low_obs$n_obs[j],
      " observations (< 1000); downstream models may be unstable.",
      call. = FALSE
    )
  }
}

# Validation ----------------------------------------------------------------
check_required_columns(prices, c("date", "symbol", "asset", "adjusted"))

stopifnot(
  "`adjusted` must be numeric"   = is.numeric(prices$adjusted),
  "`date` must be a Date"        = inherits(prices$date, "Date"),
  "all adjusted prices must be positive" = all(prices$adjusted > 0)
)

missing_after_clean <- setdiff(successful, unique(prices$symbol))
if (length(missing_after_clean) > 0) {
  stop(
    "After cleaning, the following symbols have zero observations: ",
    paste(missing_after_clean, collapse = ", "),
    call. = FALSE
  )
}

# Persist outputs -----------------------------------------------------------
out_paths <- write_csv_and_rds(
  prices,
  base_path = "data/raw/prices_adjusted_daily"
)

# Summary -------------------------------------------------------------------
cat("\n--- Download Summary ----------------------------------------\n")
cat("Total rows downloaded : ", nrow(prices), "\n", sep = "")
cat("Symbols successful    : ", paste(successful, collapse = ", "), "\n", sep = "")
cat("Symbols failed        : ",
    if (length(failed)) paste(failed, collapse = ", ") else "none",
    "\n", sep = "")
cat("Date range            : ",
    format(min(prices$date)), " to ", format(max(prices$date)),
    "\n", sep = "")
cat("Output CSV            : ", out_paths$csv, "\n", sep = "")
cat("Output RDS            : ", out_paths$rds, "\n", sep = "")
cat("\nRows per symbol:\n")
print(obs_per_symbol)
cat("-------------------------------------------------------------\n")

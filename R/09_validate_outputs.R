# ----------------------------------------------------------------------------
# 09_validate_outputs.R
#
# Purpose:
#   End-to-end validator for the project's full set of expected outputs.
#   Runs a series of file-presence, readability, column-presence, and
#   non-empty checks across:
#     - repository directory structure
#     - raw downloaded data
#     - processed datasets
#     - analytical / modelling tables
#     - report-ready tables
#     - report-ready figures
#     - backtesting-specific tables
#     - the Quarto report (HTML required, PDF optional)
#     - reproducibility files (README, AGENTS, .gitignore, renv.lock, .Rproj)
#
#   Writes:
#     - outputs/tables/final_validation_summary.{csv,rds}
#     - outputs/tables/final_validation_failures.{csv,rds}
#     - outputs/tables/final_project_status.{csv,rds}
#
#   Run from the project root: `Rscript R/09_validate_outputs.R`.
# ----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
})

source("R/utils.R")

ensure_dir("outputs/tables")

# Accumulator for individual check rows.
check_rows <- list()

add_check <- function(check_group, check_name, file_path,
                      required = TRUE, passed = TRUE,
                      status = "ok", detail = NA_character_) {
  size  <- NA_integer_
  mtime <- as.POSIXct(NA)
  if (!is.na(file_path) && file.exists(file_path)) {
    fi <- file.info(file_path)
    size  <- as.integer(fi$size)
    mtime <- fi$mtime
  }
  check_rows[[length(check_rows) + 1L]] <<- tibble::tibble(
    check_group     = check_group,
    check_name      = check_name,
    file_path       = file_path,
    required        = required,
    passed          = passed,
    status          = status,
    detail          = detail,
    file_size_bytes = size,
    last_modified   = mtime
  )
}

# Convenience: presence check for a directory.
check_dir <- function(group, path, required = TRUE) {
  if (dir.exists(path)) {
    add_check(group, path, path, required = required, passed = TRUE,
              status = "present", detail = "directory exists")
  } else {
    add_check(group, path, path, required = required, passed = FALSE,
              status = "missing", detail = "directory not found")
  }
}

# Convenience: presence + nonzero-size check for a file.
check_file <- function(group, path, required = TRUE,
                       min_size_bytes = 1L, label = NULL) {
  name <- label %||% path
  if (!file.exists(path)) {
    add_check(group, name, path, required = required, passed = FALSE,
              status = "missing", detail = "file not found")
    return(invisible(FALSE))
  }
  sz <- file.info(path)$size
  if (sz < min_size_bytes) {
    add_check(group, name, path, required = required, passed = FALSE,
              status = "empty", detail = paste0("size = ", sz, " bytes"))
    return(invisible(FALSE))
  }
  add_check(group, name, path, required = required, passed = TRUE,
            status = "present")
  invisible(TRUE)
}

# Backstop for older R without %||%.
`%||%` <- function(a, b) if (!is.null(a)) a else b

# Read a CSV+RDS pair defensively and run column checks.
check_table_columns <- function(group, name, rds_path, csv_path,
                                required_cols, required = TRUE,
                                min_rows = 1L) {
  rds_ok <- file.exists(rds_path)
  csv_ok <- file.exists(csv_path)

  data <- NULL
  read_source <- NA_character_
  if (rds_ok) {
    data <- tryCatch(readRDS(rds_path),
                     error = function(e) {
                       NULL
                     })
    read_source <- "rds"
  } else if (csv_ok) {
    data <- tryCatch(readr::read_csv(csv_path, show_col_types = FALSE),
                     error = function(e) NULL)
    read_source <- "csv"
  }

  if (is.null(data)) {
    add_check(group, paste0(name, " :: readable"),
              if (rds_ok) rds_path else csv_path,
              required = required, passed = FALSE,
              status = "unreadable",
              detail = "neither csv nor rds could be read")
    return(invisible(FALSE))
  }

  add_check(group, paste0(name, " :: readable"),
            if (read_source == "rds") rds_path else csv_path,
            required = required, passed = TRUE, status = "present",
            detail = paste0("read via ", read_source,
                            " (", nrow(data), " rows x ",
                            ncol(data), " cols)"))

  # Column presence
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) == 0L) {
    add_check(group, paste0(name, " :: columns"),
              if (read_source == "rds") rds_path else csv_path,
              required = required, passed = TRUE,
              status = "ok",
              detail = paste0("all required cols present: ",
                              paste(required_cols, collapse = ", ")))
  } else {
    add_check(group, paste0(name, " :: columns"),
              if (read_source == "rds") rds_path else csv_path,
              required = required, passed = FALSE,
              status = "missing_columns",
              detail = paste0("missing: ",
                              paste(missing_cols, collapse = ", ")))
  }

  # Non-empty
  if (nrow(data) >= min_rows) {
    add_check(group, paste0(name, " :: nonempty"),
              if (read_source == "rds") rds_path else csv_path,
              required = required, passed = TRUE,
              status = "ok",
              detail = paste0("rows = ", nrow(data)))
  } else {
    add_check(group, paste0(name, " :: nonempty"),
              if (read_source == "rds") rds_path else csv_path,
              required = required, passed = FALSE,
              status = "empty",
              detail = paste0("rows = ", nrow(data),
                              " (< ", min_rows, ")"))
  }
  invisible(TRUE)
}

# ---- repository_structure ------------------------------------------------
required_dirs <- c(
  "data/raw", "data/processed", "R",
  "outputs/figures", "outputs/tables", "outputs/tables/report_ready",
  "report"
)
for (d in required_dirs) check_dir("repository_structure", d)

# ---- raw_data ------------------------------------------------------------
for (f in c("data/raw/prices_adjusted_daily.csv",
            "data/raw/prices_adjusted_daily.rds")) {
  check_file("raw_data", f)
}
check_table_columns(
  "raw_data", "prices_adjusted_daily",
  "data/raw/prices_adjusted_daily.rds",
  "data/raw/prices_adjusted_daily.csv",
  required_cols = c("date", "symbol", "asset", "adjusted")
)

# ---- processed_data ------------------------------------------------------
processed_files <- c(
  "data/processed/returns_daily.csv",
  "data/processed/returns_daily.rds",
  "data/processed/rolling_volatility_60d.csv",
  "data/processed/rolling_volatility_60d.rds",
  "data/processed/garch_outputs.csv",
  "data/processed/garch_outputs.rds",
  "data/processed/evt_exceedances.csv",
  "data/processed/evt_exceedances.rds",
  "data/processed/var_backtest_series.csv",
  "data/processed/var_backtest_series.rds"
)
for (f in processed_files) check_file("processed_data", f)

check_table_columns(
  "processed_data", "returns_daily",
  "data/processed/returns_daily.rds",
  "data/processed/returns_daily.csv",
  required_cols = c("date", "symbol", "asset",
                    "adjusted", "log_return", "loss")
)
check_table_columns(
  "processed_data", "garch_outputs",
  "data/processed/garch_outputs.rds",
  "data/processed/garch_outputs.csv",
  required_cols = c("date", "symbol", "asset",
                    "log_return", "loss",
                    "conditional_mean", "conditional_volatility",
                    "residual", "standardised_residual", "std_resid_loss")
)
check_table_columns(
  "processed_data", "var_backtest_series",
  "data/processed/var_backtest_series.rds",
  "data/processed/var_backtest_series.csv",
  required_cols = c("date", "symbol", "asset", "model",
                    "confidence_level", "alpha",
                    "log_return", "loss", "var_loss", "violation")
)

# ---- modelling_tables ----------------------------------------------------
modelling_basenames <- c(
  "returns_summary",
  "tail_diagnostics",
  "extreme_loss_observations",
  "baseline_var_estimates",
  "baseline_var_comparison",
  "garch_parameter_estimates",
  "garch_model_summary",
  "garch_model_failures",
  "evt_parameter_estimates",
  "evt_threshold_diagnostics",
  "evt_tail_quantile_diagnostics",
  "var_es_estimates",
  "var_es_comparison",
  "var_es_model_ranking",
  "garch_evt_var_es_components",
  "var_backtesting_summary",
  "kupiec_uc_test",
  "christoffersen_independence_test",
  "var_backtesting_model_comparison",
  "var_violation_dates",
  "output_inventory",
  "missing_outputs"
)
for (b in modelling_basenames) {
  for (ext in c("csv", "rds")) {
    check_file("modelling_tables",
               file.path("outputs/tables", paste0(b, ".", ext)))
  }
}

# Spot-check column presence on key analytical tables.
check_table_columns(
  "modelling_tables", "evt_parameter_estimates",
  "outputs/tables/evt_parameter_estimates.rds",
  "outputs/tables/evt_parameter_estimates.csv",
  required_cols = c("symbol", "asset", "threshold_probability",
                    "threshold", "n_obs", "n_exceedances",
                    "exceedance_rate", "gpd_shape", "gpd_scale",
                    "fit_status")
)
check_table_columns(
  "modelling_tables", "var_es_estimates",
  "outputs/tables/var_es_estimates.rds",
  "outputs/tables/var_es_estimates.csv",
  required_cols = c("symbol", "asset", "model",
                    "confidence_level", "alpha",
                    "var_loss", "expected_shortfall_loss",
                    "method_note")
)
check_table_columns(
  "modelling_tables", "var_backtesting_model_comparison",
  "outputs/tables/var_backtesting_model_comparison.rds",
  "outputs/tables/var_backtesting_model_comparison.csv",
  required_cols = c("symbol", "asset", "model", "confidence_level",
                    "violation_ratio", "kupiec_p_value",
                    "christoffersen_p_value", "model_rank")
)

# ---- report_ready_tables -------------------------------------------------
report_ready_names <- c(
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
for (n in report_ready_names) {
  for (ext in c("csv", "rds")) {
    check_file("report_ready_tables",
               file.path("outputs/tables/report_ready",
                         paste0(n, ".", ext)))
  }
}

# ---- figures -------------------------------------------------------------
report_figures <- c(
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
)
for (f in report_figures) {
  check_file("figures", file.path("outputs/figures", f),
             min_size_bytes = 1024L)  # at least 1 KB to count as non-blank PNG
}

# ---- backtesting-specific content checks --------------------------------
bt_summary_path <- "outputs/tables/var_backtesting_summary.rds"
if (file.exists(bt_summary_path)) {
  bt_summary <- tryCatch(readRDS(bt_summary_path), error = function(e) NULL)
  if (!is.null(bt_summary)) {
    expected_models <- c("Historical", "Normal", "GARCH", "GARCH-EVT")
    observed_models <- unique(bt_summary$model)
    missing_models <- setdiff(expected_models, observed_models)
    if (length(missing_models) > 0) {
      add_check("backtesting", "models_present", bt_summary_path,
                required = TRUE, passed = FALSE,
                status = "incomplete",
                detail = paste0("missing: ",
                                paste(missing_models, collapse = ", ")))
    } else {
      add_check("backtesting", "models_present", bt_summary_path,
                required = TRUE, passed = TRUE,
                status = "ok",
                detail = "all four models present in backtest summary")
    }

    expected_cls <- c(0.95, 0.99)
    observed_cls <- sort(unique(bt_summary$confidence_level))
    if (!all(expected_cls %in% observed_cls)) {
      add_check("backtesting", "confidence_levels_present", bt_summary_path,
                required = TRUE, passed = FALSE,
                status = "incomplete",
                detail = paste0("observed: ",
                                paste(observed_cls, collapse = ", ")))
    } else {
      add_check("backtesting", "confidence_levels_present", bt_summary_path,
                required = TRUE, passed = TRUE,
                status = "ok",
                detail = "both 0.95 and 0.99 present")
    }

    # Violation ratios should mostly be finite for valid model+cl combos.
    bad_ratios <- sum(!is.finite(bt_summary$violation_ratio))
    if (bad_ratios > 0) {
      add_check("backtesting", "violation_ratios_finite", bt_summary_path,
                required = TRUE, passed = FALSE,
                status = "warn",
                detail = paste0(bad_ratios,
                                " non-finite violation_ratio row(s)"))
    } else {
      add_check("backtesting", "violation_ratios_finite", bt_summary_path,
                required = TRUE, passed = TRUE,
                status = "ok",
                detail = "all violation_ratio values finite")
    }
  }
}

# Per-symbol best-model check from the comparison table.
cmp_path <- "outputs/tables/var_backtesting_model_comparison.rds"
if (file.exists(cmp_path)) {
  cmp <- tryCatch(readRDS(cmp_path), error = function(e) NULL)
  if (!is.null(cmp)) {
    n_best_per_cl <- cmp |>
      dplyr::group_by(symbol, confidence_level) |>
      dplyr::summarise(n_rank_1 = sum(model_rank == 1L, na.rm = TRUE),
                       .groups = "drop")
    bad_ranks <- dplyr::filter(n_best_per_cl, n_rank_1 != 1L)
    if (nrow(bad_ranks) > 0) {
      add_check("backtesting", "best_model_per_cell", cmp_path,
                required = TRUE, passed = FALSE,
                status = "warn",
                detail = paste0(nrow(bad_ranks),
                                " (symbol x cl) cell(s) without ",
                                "a unique rank-1 model"))
    } else {
      add_check("backtesting", "best_model_per_cell", cmp_path,
                required = TRUE, passed = TRUE,
                status = "ok",
                detail = "each (symbol x cl) has exactly one rank-1 model")
    }
  }
}

# ---- quarto_report -------------------------------------------------------
check_file("quarto_report", "report/market_tail_risk_garch_evt.qmd",
           required = TRUE)
html_ok <- check_file("quarto_report",
                      "report/market_tail_risk_garch_evt.html",
                      required = TRUE, min_size_bytes = 1024L)
pdf_path <- "report/market_tail_risk_garch_evt.pdf"
pdf_ok <- if (file.exists(pdf_path)) {
  check_file("quarto_report", pdf_path, required = FALSE,
             min_size_bytes = 1024L)
} else {
  add_check("quarto_report", pdf_path, pdf_path,
            required = FALSE, passed = FALSE,
            status = "missing",
            detail = "PDF render is optional; run `quarto render ... --to pdf`")
  FALSE
}

# ---- reproducibility_files ----------------------------------------------
repro_files <- c(
  "README.md", "AGENTS.md", ".gitignore",
  "renv.lock", "market-tail-risk-garch-evt-r.Rproj"
)
for (f in repro_files) check_file("reproducibility_files", f)

# ---- Aggregate, persist --------------------------------------------------
summary_tbl <- dplyr::bind_rows(check_rows) |>
  dplyr::arrange(check_group, check_name)

failures <- summary_tbl |>
  dplyr::filter(!passed)

summary_paths <- write_csv_and_rds(
  summary_tbl,
  base_path = "outputs/tables/final_validation_summary"
)
failures_paths <- write_csv_and_rds(
  failures,
  base_path = "outputs/tables/final_validation_failures"
)

# ---- Project status row -------------------------------------------------
total_checks  <- nrow(summary_tbl)
passed_checks <- sum(summary_tbl$passed)
failed_checks <- total_checks - passed_checks
required_missing <- summary_tbl |>
  dplyr::filter(required & !passed) |>
  nrow()

pipeline_complete <- all(
  c("data/raw/prices_adjusted_daily.rds",
    "data/processed/var_backtest_series.rds",
    "outputs/tables/var_backtesting_model_comparison.rds",
    "outputs/tables/report_ready/table_16_project_dashboard.rds") |>
    purrr::map_lgl(file.exists)
)

status_row <- tibble::tibble(
  project_name              = "market-tail-risk-garch-evt-r",
  validation_time           = Sys.time(),
  pipeline_completed        = pipeline_complete,
  html_report_rendered      = file.exists("report/market_tail_risk_garch_evt.html"),
  pdf_report_rendered       = file.exists(pdf_path),
  total_validation_checks   = as.integer(total_checks),
  passed_validation_checks  = as.integer(passed_checks),
  failed_validation_checks  = as.integer(failed_checks),
  missing_required_files    = as.integer(required_missing),
  notes = paste0(
    "Validation summary saved to ",
    summary_paths$csv,
    if (failed_checks > 0)
      paste0("; ", failed_checks, " check(s) failed; see ",
             failures_paths$csv)
    else "; all checks passed"
  )
)

status_paths <- write_csv_and_rds(
  status_row,
  base_path = "outputs/tables/final_project_status"
)

# ---- Console summary -----------------------------------------------------
cat("\n--- Validation Summary ------------------------------------\n")
cat("Total checks    : ", total_checks,  "\n", sep = "")
cat("Passed          : ", passed_checks, "\n", sep = "")
cat("Failed          : ", failed_checks, "\n", sep = "")
cat("Required missing: ", required_missing, "\n", sep = "")

cat("\nBy group:\n")
group_stats <- summary_tbl |>
  dplyr::group_by(check_group) |>
  dplyr::summarise(
    n        = dplyr::n(),
    n_passed = sum(passed),
    n_failed = sum(!passed),
    .groups  = "drop"
  ) |>
  dplyr::arrange(check_group)
print(group_stats)

if (failed_checks > 0) {
  cat("\nFailed checks (top 30):\n")
  print(failures |>
          dplyr::select(check_group, check_name, status, detail) |>
          dplyr::slice_head(n = 30))
}

cat("\nWritten:\n")
cat("  - ", summary_paths$csv,   "\n", sep = "")
cat("  - ", summary_paths$rds,   "\n", sep = "")
cat("  - ", failures_paths$csv,  "\n", sep = "")
cat("  - ", failures_paths$rds,  "\n", sep = "")
cat("  - ", status_paths$csv,    "\n", sep = "")
cat("  - ", status_paths$rds,    "\n", sep = "")

cat("\n", strrep("-", 60), "\n", sep = "")
if (required_missing == 0L) {
  cat("VALIDATION: all required checks passed.\n")
} else {
  cat("VALIDATION: ", required_missing,
      " required check(s) failed; see failures table.\n", sep = "")
}

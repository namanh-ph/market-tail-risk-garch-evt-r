# ----------------------------------------------------------------------------
# 06_var_es_estimation.R
#
# Purpose:
#   Estimate one-day Value-at-Risk (VaR) and Expected Shortfall (ES) at 95%
#   and 99% confidence levels under four models, in a consistent positive-
#   loss-threshold convention:
#
#     - Historical : empirical loss quantile + tail mean.
#     - Normal     : parametric N(mu, sigma) loss-VaR + analytical ES.
#     - GARCH      : latest GARCH(1,1) conditional mean + sigma with normal
#                    innovation approximation for VaR and ES.
#     - GARCH-EVT  : latest GARCH state scaled by an EVT (POT-GPD) tail
#                    estimate on standardised residual losses.
#
# Expected inputs (RDS preferred, CSV fallback):
#   - data/processed/returns_daily.{rds,csv}
#   - data/processed/garch_outputs.{rds,csv}
#   - outputs/tables/evt_parameter_estimates.{rds,csv}
#
# Expected outputs:
#   - outputs/tables/var_es_estimates.{csv,rds}             (long, 4 models)
#   - outputs/tables/var_es_comparison.{csv,rds}            (wide)
#   - outputs/tables/var_es_model_ranking.{csv,rds}         (long, ranked)
#   - outputs/tables/garch_evt_var_es_components.{csv,rds}  (intermediate)
#   - outputs/figures/var_model_comparison.png
#   - outputs/figures/es_model_comparison.png
#   - outputs/figures/var_vs_es_comparison.png
#
# Notes:
#   - This script does NOT backtest; that is the job of 07_backtesting.R.
#   - GARCH and GARCH-EVT use the LATEST per-asset conditional state, i.e.
#     a one-day-ahead-style risk estimate, not a full daily VaR series.
#   - Run from the project root (e.g. `Rscript R/06_var_es_estimation.R`).
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(janitor)
  library(ggplot2)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

ensure_dir(c("outputs/tables", "outputs/figures"))

# Configuration -------------------------------------------------------------
confidence_levels <- c(0.95, 0.99)

model_levels <- c("Historical", "Normal", "GARCH", "GARCH-EVT")
method_notes <- c(
  "Historical" = "Empirical loss quantile and exceedance mean",
  "Normal"     = "Parametric normal loss VaR and ES",
  "GARCH"      = "Latest conditional mean and volatility with normal innovation approximation",
  "GARCH-EVT"  = "Latest GARCH state scaled by EVT standardised residual tail estimate"
)

ok_fit_statuses <- c("success", "successful", "fitted", "ok")

# Read inputs --------------------------------------------------------------
returns_input <- safe_read_rds_or_csv(
  rds_path = "data/processed/returns_daily.rds",
  csv_path = "data/processed/returns_daily.csv"
)
returns_raw      <- returns_input$data
returns_path_in  <- returns_input$path

garch_input <- safe_read_rds_or_csv(
  rds_path = "data/processed/garch_outputs.rds",
  csv_path = "data/processed/garch_outputs.csv"
)
garch_raw      <- garch_input$data
garch_path_in  <- garch_input$path

evt_input <- safe_read_rds_or_csv(
  rds_path = "outputs/tables/evt_parameter_estimates.rds",
  csv_path = "outputs/tables/evt_parameter_estimates.csv"
)
evt_raw      <- evt_input$data
evt_path_in  <- evt_input$path

message("Returns read         : ", nrow(returns_raw), " rows from ", returns_path_in)
message("GARCH outputs read   : ", nrow(garch_raw),   " rows from ", garch_path_in)
message("EVT parameters read  : ", nrow(evt_raw),     " rows from ", evt_path_in)

# Column validation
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
ret_low_obs <- dplyr::filter(ret_obs_counts, n_obs < 1000)
if (nrow(ret_low_obs) > 0) {
  for (j in seq_len(nrow(ret_low_obs))) {
    warning("Symbol '", ret_low_obs$symbol[j],
            "' has only ", ret_low_obs$n_obs[j],
            " valid returns (< 1000); risk estimates may be unstable.",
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
          " GARCH rows with missing / non-finite states ",
          "or non-positive conditional_volatility.", call. = FALSE)
}

garch_clean <- garch_typed |>
  dplyr::filter(
    is.finite(conditional_mean),
    is.finite(conditional_volatility),
    conditional_volatility > 0
  ) |>
  dplyr::arrange(symbol, date)

garch_dup_rows <- garch_clean |>
  dplyr::count(date, symbol) |>
  dplyr::filter(n > 1)
if (nrow(garch_dup_rows) > 0) {
  warning("Found ", nrow(garch_dup_rows),
          " duplicated date-symbol row(s) in GARCH outputs.", call. = FALSE)
}

# Latest per-asset GARCH state (one-day-ahead-style)
garch_latest <- garch_clean |>
  dplyr::group_by(symbol, asset) |>
  dplyr::slice_max(order_by = date, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::transmute(
    symbol,
    asset,
    garch_estimation_date         = date,
    latest_conditional_mean       = conditional_mean,
    latest_conditional_volatility = conditional_volatility
  )

bad_latest_vol <- garch_latest |>
  dplyr::filter(
    !is.finite(latest_conditional_volatility) |
    latest_conditional_volatility <= 0
  )
if (nrow(bad_latest_vol) > 0) {
  for (j in seq_len(nrow(bad_latest_vol))) {
    warning("Latest GARCH conditional volatility for '",
            bad_latest_vol$symbol[j],
            "' is missing, non-finite or non-positive; ",
            "GARCH / GARCH-EVT risk for this asset will be NA.",
            call. = FALSE)
  }
}

# EVT: coerce + filter to successful fits ----------------------------------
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
            "'; GARCH-EVT will be unavailable for this asset.",
            call. = FALSE)
  }
}

bad_scale <- evt_typed |>
  dplyr::filter(fit_ok & (is.na(gpd_scale) | !is.finite(gpd_scale) | gpd_scale <= 0))
if (nrow(bad_scale) > 0) {
  for (j in seq_len(nrow(bad_scale))) {
    warning("GPD scale (beta) is missing, non-finite, or non-positive for '",
            bad_scale$symbol[j],
            "'; GARCH-EVT will be unavailable for this asset.",
            call. = FALSE)
  }
}

# EVT parameter lookup, indexed by symbol
evt_params <- evt_typed |>
  dplyr::select(symbol, asset,
                threshold_probability, threshold,
                exceedance_rate, gpd_shape, gpd_scale,
                fit_status, fit_ok)

# Per-asset return-stats (for Historical / Normal estimation_date and meta) -
return_stats <- returns_clean |>
  dplyr::group_by(symbol, asset) |>
  dplyr::summarise(
    n_obs              = dplyr::n(),
    start_date         = min(date),
    end_date           = max(date),
    return_latest_date = max(date),
    .groups            = "drop"
  )

# Asset universe (intersection: must have return rows)
asset_meta <- return_stats |>
  dplyr::select(symbol, asset)

# Build long VaR/ES table + GARCH-EVT components ---------------------------
var_es_long_rows  <- list()
wide_rows         <- list()
components_rows   <- list()

# Warning accumulators
gevt_below_thr_warn  <- character(0)
gevt_shape_ge1_warn  <- character(0)
gevt_no_evt_warn     <- character(0)
gevt_bad_vol_warn    <- character(0)

for (i in seq_len(nrow(asset_meta))) {
  sym <- asset_meta$symbol[i]
  ast <- asset_meta$asset[i]

  rs <- dplyr::filter(return_stats, symbol == sym)
  asset_returns <- returns_clean |> dplyr::filter(symbol == sym)

  loss_vec    <- asset_returns$loss
  logret_vec  <- asset_returns$log_return
  ret_start   <- rs$start_date
  ret_end     <- rs$end_date
  ret_n       <- rs$n_obs
  ret_latest  <- rs$return_latest_date

  # Latest GARCH state for this asset (may be missing if asset is in returns
  # but absent from garch_outputs; defensively handled).
  glat <- dplyr::filter(garch_latest, symbol == sym)
  has_garch <- nrow(glat) == 1 &&
               is.finite(glat$latest_conditional_volatility) &&
               glat$latest_conditional_volatility > 0
  if (nrow(glat) == 1) {
    g_est_date <- glat$garch_estimation_date
    g_mu       <- glat$latest_conditional_mean
    g_sigma    <- glat$latest_conditional_volatility
  } else {
    g_est_date <- as.Date(NA)
    g_mu       <- NA_real_
    g_sigma    <- NA_real_
  }
  if (!has_garch) {
    gevt_bad_vol_warn <- unique(c(gevt_bad_vol_warn, sym))
  }

  # EVT params for this asset (may be missing / not ok / bad scale).
  ev <- dplyr::filter(evt_params, symbol == sym)
  has_evt <- nrow(ev) == 1 && isTRUE(ev$fit_ok) &&
             is.finite(ev$gpd_scale) && ev$gpd_scale > 0
  if (!has_evt) {
    gevt_no_evt_warn <- unique(c(gevt_no_evt_warn, sym))
  }

  for (cl in confidence_levels) {
    a <- 1 - cl

    # ---- Historical ----
    hist_res <- compute_historical_var_es(loss_vec, cl)

    # ---- Normal ----
    norm_res <- compute_normal_var_es(logret_vec, cl)

    # ---- GARCH (normal-innovation approximation) ----
    garch_res <- compute_garch_var_es(g_mu, g_sigma, cl)

    # ---- GARCH-EVT ----
    evt_std_var <- NA_real_
    evt_std_es  <- NA_real_
    gevt_var    <- NA_real_
    gevt_es     <- NA_real_
    calc_status <- "ok"
    calc_msg    <- NA_character_

    if (!has_garch) {
      calc_status <- "invalid_garch_state"
      calc_msg    <- "Latest GARCH conditional volatility missing or non-positive."
    } else if (!has_evt) {
      calc_status <- "no_evt_params"
      calc_msg    <- "EVT fit not available (fit_status not ok or scale invalid)."
    } else if (cl <= ev$threshold_probability) {
      calc_status <- "p_below_threshold_probability"
      calc_msg    <- paste0("confidence_level (", cl,
                            ") <= EVT threshold_probability (",
                            ev$threshold_probability, ").")
      gevt_below_thr_warn <- unique(c(gevt_below_thr_warn, sym))
    } else {
      evt_std_var <- compute_evt_std_loss_var(
        confidence_level      = cl,
        threshold_probability = ev$threshold_probability,
        threshold             = ev$threshold,
        exceedance_rate       = ev$exceedance_rate,
        gpd_shape             = ev$gpd_shape,
        gpd_scale             = ev$gpd_scale
      )
      if (is.finite(evt_std_var)) {
        gevt_var <- -g_mu + g_sigma * evt_std_var
      } else {
        calc_status <- "evt_std_var_invalid"
        calc_msg    <- "EVT standardised-loss VaR could not be computed."
      }

      # ES: undefined when xi >= 1
      if (!is.na(ev$gpd_shape) && is.finite(ev$gpd_shape) &&
          ev$gpd_shape >= 1) {
        evt_std_es <- NA_real_
        gevt_es    <- NA_real_
        if (is.na(calc_msg)) {
          calc_status <- "es_undefined_shape_ge_1"
          calc_msg    <- paste0("GPD shape xi = ", round(ev$gpd_shape, 4),
                                " >= 1; Expected Shortfall is undefined.")
        }
        gevt_shape_ge1_warn <- unique(c(gevt_shape_ge1_warn, sym))
      } else if (is.finite(evt_std_var)) {
        evt_std_es <- compute_evt_std_loss_es(
          evt_std_loss_var = evt_std_var,
          threshold        = ev$threshold,
          gpd_shape        = ev$gpd_shape,
          gpd_scale        = ev$gpd_scale
        )
        if (is.finite(evt_std_es)) {
          gevt_es <- -g_mu + g_sigma * evt_std_es
        }
      }
    }

    # ---- Long rows for each of the 4 models ----
    model_outputs <- tibble::tibble(
      model    = factor(model_levels, levels = model_levels),
      var_loss = c(hist_res$var, norm_res$var, garch_res$var, gevt_var),
      es_loss  = c(hist_res$es,  norm_res$es,  garch_res$es,  gevt_es)
    )

    long_block <- model_outputs |>
      dplyr::mutate(
        symbol                  = sym,
        asset                   = ast,
        confidence_level        = cl,
        alpha                   = a,
        n_obs                   = ret_n,
        start_date              = ret_start,
        end_date                = ret_end,
        estimation_date         = dplyr::case_when(
          as.character(model) %in% c("Historical", "Normal") ~ ret_latest,
          as.character(model) %in% c("GARCH", "GARCH-EVT")    ~ g_est_date,
          TRUE                                                 ~ as.Date(NA)
        ),
        method_note             = unname(method_notes[as.character(model)]),
        expected_shortfall_loss = es_loss
      ) |>
      dplyr::select(
        symbol, asset, model,
        confidence_level, alpha,
        n_obs, start_date, end_date, estimation_date,
        var_loss, expected_shortfall_loss, method_note
      )
    var_es_long_rows[[length(var_es_long_rows) + 1L]] <- long_block

    # ---- Wide row ----
    wide_rows[[length(wide_rows) + 1L]] <- tibble::tibble(
      symbol           = sym,
      asset            = ast,
      confidence_level = cl,
      historical_var   = hist_res$var,
      historical_es    = hist_res$es,
      normal_var       = norm_res$var,
      normal_es        = norm_res$es,
      garch_var        = garch_res$var,
      garch_es         = garch_res$es,
      garch_evt_var    = gevt_var,
      garch_evt_es     = gevt_es
    )

    # ---- GARCH-EVT components row ----
    components_rows[[length(components_rows) + 1L]] <- tibble::tibble(
      symbol                        = sym,
      asset                         = ast,
      confidence_level              = cl,
      alpha                         = a,
      estimation_date               = g_est_date,
      latest_conditional_mean       = g_mu,
      latest_conditional_volatility = g_sigma,
      threshold_probability         = if (nrow(ev) == 1) ev$threshold_probability else NA_real_,
      threshold                     = if (nrow(ev) == 1) ev$threshold else NA_real_,
      exceedance_rate               = if (nrow(ev) == 1) ev$exceedance_rate else NA_real_,
      gpd_shape                     = if (nrow(ev) == 1) ev$gpd_shape else NA_real_,
      gpd_scale                     = if (nrow(ev) == 1) ev$gpd_scale else NA_real_,
      evt_standardised_loss_var     = evt_std_var,
      evt_standardised_loss_es      = evt_std_es,
      garch_evt_var                 = gevt_var,
      garch_evt_es                  = gevt_es,
      calculation_status            = calc_status,
      error_message                 = calc_msg
    )
  }
}

var_es_long  <- dplyr::bind_rows(var_es_long_rows) |>
  dplyr::mutate(model = as.character(model)) |>
  dplyr::arrange(symbol, confidence_level,
                 factor(model, levels = model_levels))

var_es_wide  <- dplyr::bind_rows(wide_rows) |>
  dplyr::arrange(symbol, confidence_level)

garch_evt_components <- dplyr::bind_rows(components_rows) |>
  dplyr::arrange(symbol, confidence_level)

# Final validation
if (nrow(var_es_long) == 0) {
  stop("Final VaR/ES table is empty.", call. = FALSE)
}
if (all(is.na(var_es_long$var_loss))) {
  stop("All VaR estimates are missing.", call. = FALSE)
}
if (all(is.na(var_es_long$expected_shortfall_loss))) {
  stop("All Expected Shortfall estimates are missing.", call. = FALSE)
}

# Negative VaR / ES-below-VaR warnings
negative_var <- dplyr::filter(var_es_long, !is.na(var_loss) & var_loss < 0)
if (nrow(negative_var) > 0) {
  warning("Found ", nrow(negative_var),
          " negative VaR estimate(s); positive-loss-threshold convention violated. ",
          "Affected rows: ",
          paste(paste0(negative_var$symbol, "/", negative_var$model,
                       "@", negative_var$confidence_level),
                collapse = ", "),
          ".", call. = FALSE)
}

es_below_var <- dplyr::filter(
  var_es_long,
  !is.na(var_loss) & !is.na(expected_shortfall_loss) &
  expected_shortfall_loss < var_loss
)
if (nrow(es_below_var) > 0) {
  warning("Found ", nrow(es_below_var),
          " row(s) where Expected Shortfall is below VaR; ",
          "this should not occur by definition. Affected: ",
          paste(paste0(es_below_var$symbol, "/", es_below_var$model,
                       "@", es_below_var$confidence_level),
                collapse = ", "),
          ".", call. = FALSE)
}

# Model ranking table -------------------------------------------------------
var_es_ranking <- var_es_long |>
  dplyr::group_by(symbol, asset, confidence_level) |>
  dplyr::mutate(
    var_rank_desc = dplyr::if_else(
      is.na(var_loss), NA_integer_,
      as.integer(dplyr::min_rank(dplyr::desc(var_loss)))
    ),
    es_rank_desc = dplyr::if_else(
      is.na(expected_shortfall_loss), NA_integer_,
      as.integer(dplyr::min_rank(dplyr::desc(expected_shortfall_loss)))
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::select(
    symbol, asset, confidence_level, model,
    var_loss, expected_shortfall_loss,
    var_rank_desc, es_rank_desc
  ) |>
  dplyr::arrange(symbol, confidence_level, var_rank_desc)

# Persist tables
long_paths       <- write_csv_and_rds(var_es_long,
                                      "outputs/tables/var_es_estimates")
wide_paths       <- write_csv_and_rds(var_es_wide,
                                      "outputs/tables/var_es_comparison")
ranking_paths    <- write_csv_and_rds(var_es_ranking,
                                      "outputs/tables/var_es_model_ranking")
components_paths <- write_csv_and_rds(garch_evt_components,
                                      "outputs/tables/garch_evt_var_es_components")

# Figures -------------------------------------------------------------------
base_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold"),
    strip.text       = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text.x      = ggplot2::element_text(angle = 25, hjust = 1),
    legend.position  = "bottom"
  )

# A consistent factor order so all figures use the same x / colour ordering.
var_es_plot <- var_es_long |>
  dplyr::mutate(
    model            = factor(model, levels = model_levels),
    confidence_label = paste0(format(100 * confidence_level), "% confidence")
  )

model_palette <- c(
  "Historical" = "#1f77b4",
  "Normal"     = "#2ca02c",
  "GARCH"      = "#ff7f0e",
  "GARCH-EVT"  = "#d62728"
)

# (a) VaR comparison
p_var <- ggplot2::ggplot(
  var_es_plot,
  ggplot2::aes(x = model, y = var_loss, fill = model)
) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(
    ggplot2::aes(label = ifelse(is.na(var_loss), "NA",
                                sprintf("%.3f", var_loss))),
    vjust = -0.3, size = 3
  ) +
  ggplot2::scale_fill_manual(values = model_palette, guide = "none") +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = NULL,
    y = "VaR (positive loss)",
    title = "Value-at-Risk by model, asset, and confidence level"
  ) +
  base_theme

save_plot_png(
  p_var,
  "outputs/figures/var_model_comparison.png",
  width = 11, height = 9
)

# (b) ES comparison
p_es <- ggplot2::ggplot(
  var_es_plot,
  ggplot2::aes(x = model, y = expected_shortfall_loss, fill = model)
) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(
    ggplot2::aes(label = ifelse(is.na(expected_shortfall_loss), "NA",
                                sprintf("%.3f", expected_shortfall_loss))),
    vjust = -0.3, size = 3
  ) +
  ggplot2::scale_fill_manual(values = model_palette, guide = "none") +
  ggplot2::facet_grid(asset ~ confidence_label, scales = "free_y") +
  ggplot2::labs(
    x = NULL,
    y = "Expected Shortfall (positive loss)",
    title = "Expected Shortfall by model, asset, and confidence level"
  ) +
  base_theme

save_plot_png(
  p_es,
  "outputs/figures/es_model_comparison.png",
  width = 11, height = 9
)

# (c) VaR vs ES scatter
p_vs <- var_es_plot |>
  dplyr::filter(!is.na(var_loss) & !is.na(expected_shortfall_loss)) |>
  ggplot2::ggplot(
    ggplot2::aes(x = var_loss, y = expected_shortfall_loss,
                 colour = model, shape = model)
  ) +
  ggplot2::geom_abline(slope = 1, intercept = 0,
                       linetype = "dashed", colour = "grey60") +
  ggplot2::geom_point(size = 3, alpha = 0.85) +
  ggplot2::geom_text(
    ggplot2::aes(label = asset),
    vjust = -0.8, size = 3, show.legend = FALSE
  ) +
  ggplot2::scale_colour_manual(values = model_palette) +
  ggplot2::facet_wrap(~ confidence_label, scales = "free", ncol = 2) +
  ggplot2::labs(
    x = "VaR (positive loss)",
    y = "Expected Shortfall (positive loss)",
    title = "Expected Shortfall vs. Value-at-Risk",
    subtitle = "Dashed line: ES = VaR identity; points should lie above it",
    colour = NULL, shape = NULL
  ) +
  base_theme

save_plot_png(
  p_vs,
  "outputs/figures/var_vs_es_comparison.png",
  width = 11, height = 6
)

# Console summary -----------------------------------------------------------
table_paths <- c(
  long_paths$csv,       long_paths$rds,
  wide_paths$csv,       wide_paths$rds,
  ranking_paths$csv,    ranking_paths$rds,
  components_paths$csv, components_paths$rds
)
figure_paths <- c(
  "outputs/figures/var_model_comparison.png",
  "outputs/figures/es_model_comparison.png",
  "outputs/figures/var_vs_es_comparison.png"
)

cat("\n--- VaR / Expected Shortfall Summary ----------------------\n")
cat("Inputs:\n")
cat("  returns          : ", returns_path_in, " (", nrow(returns_raw), " rows)\n", sep = "")
cat("  GARCH outputs    : ", garch_path_in,   " (", nrow(garch_raw),   " rows)\n", sep = "")
cat("  EVT parameters   : ", evt_path_in,     " (", nrow(evt_raw),     " rows)\n", sep = "")
cat("Confidence levels  : ", paste(confidence_levels, collapse = ", "), "\n", sep = "")
cat("Models             : ", paste(model_levels, collapse = ", "), "\n", sep = "")
cat("Symbols processed  : ",
    paste(sort(unique(var_es_long$symbol)), collapse = ", "), "\n", sep = "")

cat("\nTables / data files written:\n")
for (p in table_paths) cat("  - ", p, "\n", sep = "")
cat("\nFigures written:\n")
for (p in figure_paths) cat("  - ", p, "\n", sep = "")

cat("\nWide VaR/ES comparison (positive-loss-threshold convention):\n")
print(var_es_wide)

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
    paste0(nrow(ret_dup_rows), " duplicated date-symbol return row(s) in input."))
}
if (nrow(garch_dup_rows) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(nrow(garch_dup_rows), " duplicated date-symbol GARCH row(s) in input."))
}
if (nrow(ret_low_obs) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("Assets with <1000 return obs: ",
           paste(ret_low_obs$symbol, collapse = ", "), "."))
}
if (length(gevt_no_evt_warn) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("EVT params unavailable for: ",
           paste(gevt_no_evt_warn, collapse = ", "), "."))
}
if (length(gevt_bad_vol_warn) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("Bad latest GARCH state for: ",
           paste(gevt_bad_vol_warn, collapse = ", "), "."))
}
if (length(gevt_below_thr_warn) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("GARCH-EVT skipped (p <= threshold_probability) for: ",
           paste(gevt_below_thr_warn, collapse = ", "), "."))
}
if (length(gevt_shape_ge1_warn) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0("GARCH-EVT ES = NA (xi >= 1) for: ",
           paste(gevt_shape_ge1_warn, collapse = ", "), "."))
}
if (nrow(negative_var) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(nrow(negative_var), " negative VaR estimate(s)."))
}
if (nrow(es_below_var) > 0) {
  warning_msgs <- c(warning_msgs,
    paste0(nrow(es_below_var), " ES < VaR row(s)."))
}
if (length(warning_msgs) > 0) {
  cat("\nWarnings:\n")
  for (m in warning_msgs) cat("  - ", m, "\n", sep = "")
} else {
  cat("\nNo warnings.\n")
}
cat("-----------------------------------------------------------\n")

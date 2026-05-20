# ----------------------------------------------------------------------------
# 05_evt_model.R
#
# Purpose:
#   Apply Extreme Value Theory via the Peaks-Over-Threshold (POT) method to
#   the GARCH standardised residual losses produced in 04_garch_model.R. For
#   each asset:
#     1. Select a high threshold from the empirical distribution of
#        std_resid_loss (default: 95th percentile).
#     2. Fit a Generalised Pareto Distribution (GPD) to the threshold
#        exceedances using evir::gpd().
#     3. Compute tail-quantile diagnostics from the GPD fit.
#     4. Produce threshold-selection diagnostics across a grid of candidate
#        threshold probabilities to support sensitivity inspection.
#
# Expected inputs (whichever exists first; RDS preferred):
#   - data/processed/garch_outputs.rds
#   - data/processed/garch_outputs.csv
#   with columns: date, symbol, asset, log_return, loss, conditional_mean,
#                 conditional_volatility, residual, standardised_residual,
#                 std_resid_loss.
#
# Expected outputs:
#   Tables:
#     - outputs/tables/evt_parameter_estimates.{csv,rds}
#     - outputs/tables/evt_threshold_diagnostics.{csv,rds}
#     - outputs/tables/evt_tail_quantile_diagnostics.{csv,rds}
#   Processed data:
#     - data/processed/evt_exceedances.{csv,rds}
#   Figures (PNG, under outputs/figures/):
#     - evt_mean_residual_life.png
#     - evt_threshold_exceedances.png
#     - evt_exceedance_density.png
#     - evt_tail_fit.png
#
# Notes:
#   - This script fits one GPD per asset on standardised residual losses
#     (std_resid_loss = -standardised_residual). The combination with the
#     GARCH conditional sigma to produce the final dynamic VaR / ES is the
#     job of script 06.
#   - Run from the project root (e.g. `Rscript R/05_evt_model.R`).
# ----------------------------------------------------------------------------

# Packages ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(janitor)
  library(evir)
  library(ggplot2)
})

# Project helpers -----------------------------------------------------------
source("R/utils.R")

ensure_dir(c(
  "data/processed",
  "outputs/tables",
  "outputs/figures"
))

# Configuration -------------------------------------------------------------
threshold_probability <- 0.95
threshold_grid        <- seq(0.90, 0.975, by = 0.005)
tail_probabilities    <- c(0.95, 0.975, 0.99, 0.995)
min_exceedances_warn  <- 30L

# Read input ----------------------------------------------------------------
input <- safe_read_rds_or_csv(
  rds_path = "data/processed/garch_outputs.rds",
  csv_path = "data/processed/garch_outputs.csv"
)
garch_raw  <- input$data
input_path <- input$path

message("Read ", nrow(garch_raw), " GARCH output rows from: ", input_path)

required_cols <- c(
  "date", "symbol", "asset",
  "log_return", "loss",
  "conditional_mean", "conditional_volatility",
  "residual", "standardised_residual", "std_resid_loss"
)
check_required_columns(garch_raw, required_cols)

# Coerce + clean ------------------------------------------------------------
garch_typed <- garch_raw |>
  dplyr::mutate(
    date                   = as.Date(date),
    log_return             = suppressWarnings(as.numeric(log_return)),
    loss                   = suppressWarnings(as.numeric(loss)),
    conditional_mean       = suppressWarnings(as.numeric(conditional_mean)),
    conditional_volatility = suppressWarnings(as.numeric(conditional_volatility)),
    residual               = suppressWarnings(as.numeric(residual)),
    standardised_residual  = suppressWarnings(as.numeric(standardised_residual)),
    std_resid_loss         = suppressWarnings(as.numeric(std_resid_loss))
  )

non_finite_count <- sum(
  !is.finite(garch_typed$std_resid_loss) |
  !is.finite(garch_typed$conditional_mean) |
  !is.finite(garch_typed$conditional_volatility) |
  garch_typed$conditional_volatility <= 0
)
if (non_finite_count > 0) {
  warning(
    "Removing ", non_finite_count,
    " row(s) with missing / non-finite std_resid_loss / conditional_mean ",
    "or non-positive conditional_volatility.",
    call. = FALSE
  )
}

garch_clean <- garch_typed |>
  dplyr::filter(
    is.finite(std_resid_loss),
    is.finite(conditional_mean),
    is.finite(conditional_volatility),
    conditional_volatility > 0
  ) |>
  dplyr::arrange(symbol, date)

if (nrow(garch_clean) == 0 || all(!is.finite(garch_clean$std_resid_loss))) {
  stop("No valid std_resid_loss observations remain after cleaning.",
       call. = FALSE)
}

# Duplicate check
dup_rows <- garch_clean |>
  dplyr::count(date, symbol) |>
  dplyr::filter(n > 1)
if (nrow(dup_rows) > 0) {
  warning(
    "Found ", nrow(dup_rows),
    " duplicated date-symbol row(s) in GARCH outputs.",
    call. = FALSE
  )
}

# Per-asset counts and low-obs warning
obs_counts <- garch_clean |>
  dplyr::count(symbol, name = "n_obs") |>
  dplyr::arrange(symbol)

low_obs <- dplyr::filter(obs_counts, n_obs < 1000)
if (nrow(low_obs) > 0) {
  for (j in seq_len(nrow(low_obs))) {
    warning(
      "Symbol '", low_obs$symbol[j], "' has only ", low_obs$n_obs[j],
      " valid observations (< 1000); EVT estimates may be unstable.",
      call. = FALSE
    )
  }
}

asset_meta <- garch_clean |>
  dplyr::distinct(symbol, asset) |>
  dplyr::arrange(symbol)

# Threshold diagnostics table ----------------------------------------------
# Computed independent of GPD fitting so it is always available.
threshold_diag_list <- list()
for (i in seq_len(nrow(asset_meta))) {
  sym <- asset_meta$symbol[i]
  ast <- asset_meta$asset[i]
  losses <- garch_clean$std_resid_loss[garch_clean$symbol == sym]

  for (u_prob in threshold_grid) {
    u <- as.numeric(stats::quantile(losses, probs = u_prob,
                                    na.rm = TRUE, names = FALSE))
    n_total <- length(losses)
    n_exc   <- sum(losses > u, na.rm = TRUE)
    threshold_diag_list[[length(threshold_diag_list) + 1L]] <- tibble::tibble(
      symbol                = sym,
      asset                 = ast,
      threshold_probability = u_prob,
      threshold             = u,
      n_obs                 = n_total,
      n_exceedances         = n_exc,
      exceedance_rate       = if (n_total > 0) n_exc / n_total else NA_real_,
      mean_excess           = compute_mean_excess(losses, u)
    )
  }
}
threshold_diag_tbl <- dplyr::bind_rows(threshold_diag_list) |>
  dplyr::arrange(symbol, threshold_probability)

threshold_diag_paths <- write_csv_and_rds(
  threshold_diag_tbl,
  base_path = "outputs/tables/evt_threshold_diagnostics"
)

# GPD fit per asset ---------------------------------------------------------
param_rows         <- list()
exceedance_rows    <- list()
tail_quantile_rows <- list()
failed_symbols     <- character(0)
low_exc_warned     <- character(0)
bad_scale_warned   <- character(0)
bad_shape_warned   <- character(0)
shape_ge_one       <- character(0)

# Defensive extraction of GPD params: evir::gpd object structure can vary
# across versions, so we try named lookup first, then positional fallback.
get_named_or_pos <- function(x, key, pos) {
  if (is.null(x)) return(NA_real_)
  if (!is.null(names(x)) && key %in% names(x)) return(as.numeric(x[[key]]))
  if (length(x) >= pos) return(as.numeric(x[[pos]]))
  NA_real_
}

extract_gpd_params <- function(fit) {
  pe <- tryCatch(fit$par.ests, error = function(e) NULL)
  ps <- tryCatch(fit$par.ses,  error = function(e) NULL)
  list(
    shape    = get_named_or_pos(pe, "xi",   1),
    scale    = get_named_or_pos(pe, "beta", 2),
    shape_se = get_named_or_pos(ps, "xi",   1),
    scale_se = get_named_or_pos(ps, "beta", 2)
  )
}

for (i in seq_len(nrow(asset_meta))) {
  sym <- asset_meta$symbol[i]
  ast <- asset_meta$asset[i]

  asset_data <- garch_clean |>
    dplyr::filter(symbol == sym) |>
    dplyr::arrange(date)
  losses <- asset_data$std_resid_loss
  n_total <- length(losses)

  thr   <- as.numeric(stats::quantile(losses, probs = threshold_probability,
                                      na.rm = TRUE, names = FALSE))
  n_exc <- sum(losses > thr, na.rm = TRUE)
  exc_rate <- if (n_total > 0) n_exc / n_total else NA_real_

  message(
    "Fitting GPD for ", sym, " (", ast, "): threshold@", threshold_probability,
    " = ", signif(thr, 4), ", n_exceedances = ", n_exc, "/", n_total
  )

  if (n_exc < min_exceedances_warn) {
    low_exc_warned <- c(low_exc_warned, sym)
    warning(
      "Symbol '", sym, "' has only ", n_exc,
      " exceedances above the ", threshold_probability,
      " threshold (< ", min_exceedances_warn,
      "); GPD parameter estimates may be unstable.",
      call. = FALSE
    )
  }

  fit_res <- if (n_exc >= 2L) {
    safe_gpd_fit(losses, threshold = thr)
  } else {
    list(fit = NULL,
         error = paste0("Too few exceedances (", n_exc,
                        ") to fit a GPD."))
  }

  fit_ok <- is.null(fit_res$error)
  conv_status <- NA_real_
  params <- list(shape = NA_real_, scale = NA_real_,
                 shape_se = NA_real_, scale_se = NA_real_)

  if (fit_ok) {
    params <- extract_gpd_params(fit_res$fit)
    conv_status <- tryCatch(as.numeric(fit_res$fit$converged),
                            error = function(e) NA_real_)

    if (is.na(params$scale) || !is.finite(params$scale) || params$scale <= 0) {
      bad_scale_warned <- c(bad_scale_warned, sym)
      warning(
        "GPD scale (beta) is missing, non-finite, or non-positive for '",
        sym, "'.", call. = FALSE
      )
    }
    if (is.na(params$shape) || !is.finite(params$shape)) {
      bad_shape_warned <- c(bad_shape_warned, sym)
      warning(
        "GPD shape (xi) is missing or non-finite for '", sym, "'.",
        call. = FALSE
      )
    }
    if (!is.na(params$shape) && is.finite(params$shape) && params$shape >= 1) {
      shape_ge_one <- c(shape_ge_one, sym)
      warning(
        "GPD shape xi = ", round(params$shape, 4), " >= 1 for '", sym,
        "'; Expected Shortfall is theoretically unstable or undefined ",
        "under this tail.",
        call. = FALSE
      )
    }
  } else {
    failed_symbols <- c(failed_symbols, sym)
    message("  FAILED: ", fit_res$error)
  }

  # Parameter row (always emitted, even on failure)
  param_rows[[sym]] <- tibble::tibble(
    symbol                = sym,
    asset                 = ast,
    threshold_probability = threshold_probability,
    threshold             = thr,
    n_obs                 = n_total,
    n_exceedances         = n_exc,
    exceedance_rate       = exc_rate,
    gpd_shape             = params$shape,
    gpd_scale             = params$scale,
    gpd_shape_se          = params$shape_se,
    gpd_scale_se          = params$scale_se,
    convergence_status    = conv_status,
    fit_status            = if (fit_ok) "ok" else "failed",
    error_message         = if (fit_ok) NA_character_ else fit_res$error
  )

  # Exceedance rows (empirical: always computable, even if fit failed)
  if (n_exc > 0) {
    exc <- asset_data |>
      dplyr::filter(std_resid_loss > thr) |>
      dplyr::arrange(dplyr::desc(std_resid_loss)) |>
      dplyr::mutate(
        threshold       = thr,
        exceedance      = std_resid_loss - thr,
        exceedance_rank = dplyr::row_number()
      ) |>
      dplyr::select(date, symbol, asset, std_resid_loss,
                    threshold, exceedance, exceedance_rank)
    exceedance_rows[[sym]] <- exc
  }

  # Tail-quantile rows (NA-quantile if fit failed or inputs invalid)
  for (p_target in tail_probabilities) {
    q_p <- compute_evt_quantile(
      p                     = p_target,
      threshold_probability = threshold_probability,
      threshold             = thr,
      exceedance_rate       = exc_rate,
      gpd_shape             = params$shape,
      gpd_scale             = params$scale
    )
    tail_quantile_rows[[length(tail_quantile_rows) + 1L]] <- tibble::tibble(
      symbol                       = sym,
      asset                        = ast,
      threshold_probability        = threshold_probability,
      target_probability           = p_target,
      threshold                    = thr,
      exceedance_rate              = exc_rate,
      gpd_shape                    = params$shape,
      gpd_scale                    = params$scale,
      evt_standardised_loss_quantile = q_p
    )
  }
}

evt_params <- dplyr::bind_rows(param_rows) |>
  dplyr::arrange(symbol)

# Exceedance dataset: guarantee columns even when empty.
exceedance_template <- tibble::tibble(
  date            = as.Date(character(0)),
  symbol          = character(0),
  asset           = character(0),
  std_resid_loss  = numeric(0),
  threshold       = numeric(0),
  exceedance      = numeric(0),
  exceedance_rank = integer(0)
)
evt_exceedances <- if (length(exceedance_rows) > 0) {
  dplyr::bind_rows(exceedance_rows) |>
    dplyr::arrange(symbol, exceedance_rank)
} else {
  exceedance_template
}

evt_tail_quantiles <- dplyr::bind_rows(tail_quantile_rows) |>
  dplyr::arrange(symbol, target_probability)

successful_symbols <- evt_params$symbol[evt_params$fit_status == "ok"]
if (length(successful_symbols) == 0) {
  # Save what we have for post-mortem before aborting.
  write_csv_and_rds(evt_params,         "outputs/tables/evt_parameter_estimates")
  write_csv_and_rds(evt_exceedances,    "data/processed/evt_exceedances")
  write_csv_and_rds(evt_tail_quantiles, "outputs/tables/evt_tail_quantile_diagnostics")
  stop("No EVT models were successfully fitted.", call. = FALSE)
}

param_paths     <- write_csv_and_rds(evt_params,
                                     "outputs/tables/evt_parameter_estimates")
exc_paths       <- write_csv_and_rds(evt_exceedances,
                                     "data/processed/evt_exceedances")
quantile_paths  <- write_csv_and_rds(evt_tail_quantiles,
                                     "outputs/tables/evt_tail_quantile_diagnostics")

# Figures -------------------------------------------------------------------
base_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold"),
    strip.text       = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  )

# (a) Mean residual life plot
p_mrl <- ggplot2::ggplot(
  threshold_diag_tbl,
  ggplot2::aes(x = threshold, y = mean_excess)
) +
  ggplot2::geom_line(colour = "steelblue") +
  ggplot2::geom_point(size = 1.4, colour = "steelblue") +
  ggplot2::facet_wrap(~ asset, scales = "free") +
  ggplot2::labs(
    x = "Threshold u (std_resid_loss units)",
    y = "Mean excess  E[X - u | X > u]",
    title = "Mean residual life plot",
    subtitle = paste0("Threshold candidates: q",
                      min(threshold_grid), " to q",
                      max(threshold_grid))
  ) +
  base_theme

save_plot_png(
  p_mrl,
  "outputs/figures/evt_mean_residual_life.png",
  width = 11, height = 5
)

# (b) Threshold exceedance plot: std_resid_loss series with per-asset
#     threshold line and exceedances highlighted.
selected_thresholds <- evt_params |>
  dplyr::select(symbol, asset, threshold)

losses_marked <- garch_clean |>
  dplyr::left_join(selected_thresholds, by = c("symbol", "asset")) |>
  dplyr::mutate(is_exceedance = std_resid_loss > threshold)

exc_points <- dplyr::filter(losses_marked, is_exceedance)

p_thr_exc <- ggplot2::ggplot(
  losses_marked,
  ggplot2::aes(x = date, y = std_resid_loss)
) +
  ggplot2::geom_segment(
    ggplot2::aes(xend = date, yend = 0),
    colour = "grey75", linewidth = 0.25
  ) +
  ggplot2::geom_point(
    data = exc_points,
    ggplot2::aes(x = date, y = std_resid_loss),
    colour = "firebrick", size = 0.8
  ) +
  ggplot2::geom_hline(
    data = selected_thresholds,
    ggplot2::aes(yintercept = threshold),
    colour = "firebrick", linetype = "dashed"
  ) +
  ggplot2::facet_wrap(~ asset, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = "Date",
    y = "Standardised residual loss",
    title = paste0("POT threshold exceedances (u = q",
                   threshold_probability, ")"),
    subtitle = "Red dashed line: per-asset threshold; red points: exceedances"
  ) +
  base_theme

save_plot_png(
  p_thr_exc,
  "outputs/figures/evt_threshold_exceedances.png",
  width = 10, height = 7
)

# (c) Exceedance density plot
if (nrow(evt_exceedances) > 0) {
  p_density <- ggplot2::ggplot(
    evt_exceedances,
    ggplot2::aes(x = exceedance)
  ) +
    ggplot2::geom_density(fill = "steelblue", alpha = 0.35, colour = NA) +
    ggplot2::geom_rug(sides = "b", colour = "steelblue", alpha = 0.4) +
    ggplot2::facet_wrap(~ asset, scales = "free") +
    ggplot2::labs(
      x = "Exceedance  (std_resid_loss - u)",
      y = "Density",
      title = "Empirical density of threshold exceedances"
    ) +
    base_theme
} else {
  p_density <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0,
                      label = "No exceedances available") +
    base_theme
}

save_plot_png(
  p_density,
  "outputs/figures/evt_exceedance_density.png",
  width = 11, height = 5
)

# (d) EVT tail fit plot: sorted empirical exceedance points on a P[X<=x]
#     axis, with overlaid fitted EVT tail-quantile points at the diagnostic
#     target probabilities. Handles fits that failed (those assets only
#     show the empirical layer; failed-quantile rows have NA q_p and are
#     dropped before plotting).
empirical_tail <- if (nrow(evt_exceedances) > 0) {
  evt_exceedances |>
    dplyr::group_by(symbol, asset) |>
    dplyr::arrange(std_resid_loss, .by_group = TRUE) |>
    dplyr::mutate(
      empirical_prob = threshold_probability +
        (1 - threshold_probability) * ((dplyr::row_number() - 0.5) / dplyr::n())
    ) |>
    dplyr::ungroup() |>
    dplyr::transmute(
      symbol, asset,
      x = std_resid_loss,
      probability = empirical_prob,
      layer = "Empirical exceedance"
    )
} else {
  tibble::tibble(symbol = character(0), asset = character(0),
                 x = numeric(0), probability = numeric(0),
                 layer = character(0))
}

fitted_tail <- evt_tail_quantiles |>
  dplyr::filter(is.finite(evt_standardised_loss_quantile)) |>
  dplyr::transmute(
    symbol, asset,
    x = evt_standardised_loss_quantile,
    probability = target_probability,
    layer = "EVT fitted quantile"
  )

tail_fit_data <- dplyr::bind_rows(empirical_tail, fitted_tail)

p_tail_fit <- if (nrow(tail_fit_data) > 0) {
  ggplot2::ggplot(
    tail_fit_data,
    ggplot2::aes(x = x, y = probability,
                 colour = layer, shape = layer, size = layer)
  ) +
    ggplot2::geom_point(alpha = 0.7) +
    ggplot2::scale_colour_manual(values = c(
      "Empirical exceedance" = "steelblue",
      "EVT fitted quantile"  = "firebrick"
    )) +
    ggplot2::scale_shape_manual(values = c(
      "Empirical exceedance" = 16,
      "EVT fitted quantile"  = 17
    )) +
    ggplot2::scale_size_manual(values = c(
      "Empirical exceedance" = 1.1,
      "EVT fitted quantile"  = 3.2
    )) +
    ggplot2::facet_wrap(~ asset, scales = "free_x") +
    ggplot2::labs(
      x = "Standardised residual loss",
      y = expression(Pr(X <= x)),
      colour = NULL, shape = NULL, size = NULL,
      title = "EVT tail fit",
      subtitle = paste0(
        "Empirical exceedance probabilities above the ",
        threshold_probability,
        " threshold vs. fitted GPD quantiles at p = ",
        paste(tail_probabilities, collapse = ", ")
      )
    ) +
    base_theme +
    ggplot2::theme(legend.position = "bottom")
} else {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0,
                      label = "No EVT tail-fit data available") +
    base_theme
}

save_plot_png(
  p_tail_fit,
  "outputs/figures/evt_tail_fit.png",
  width = 11, height = 6
)

# Console summary -----------------------------------------------------------
table_paths <- c(
  param_paths$csv,          param_paths$rds,
  exc_paths$csv,            exc_paths$rds,
  threshold_diag_paths$csv, threshold_diag_paths$rds,
  quantile_paths$csv,       quantile_paths$rds
)
figure_paths <- c(
  "outputs/figures/evt_mean_residual_life.png",
  "outputs/figures/evt_threshold_exceedances.png",
  "outputs/figures/evt_exceedance_density.png",
  "outputs/figures/evt_tail_fit.png"
)

cat("\n--- EVT (POT + GPD) Summary --------------------------------\n")
cat("Input file              : ", input_path, "\n", sep = "")
cat("GARCH output rows read  : ", nrow(garch_raw), "\n", sep = "")
cat("Valid rows used         : ", nrow(garch_clean), "\n", sep = "")
cat("Threshold probability   : ", threshold_probability, "\n", sep = "")
cat("Threshold grid          : ",
    paste(range(threshold_grid), collapse = " to "), "\n", sep = "")
cat("Tail probabilities      : ",
    paste(tail_probabilities, collapse = ", "), "\n", sep = "")
cat("Symbols fitted (",
    length(successful_symbols), "): ",
    paste(successful_symbols, collapse = ", "), "\n", sep = "")
cat("Symbols failed (",
    length(failed_symbols), "): ",
    if (length(failed_symbols)) paste(failed_symbols, collapse = ", ") else "none",
    "\n", sep = "")

cat("\nExceedance counts by symbol:\n")
print(evt_params |>
        dplyr::select(symbol, asset, threshold,
                      n_obs, n_exceedances, exceedance_rate))

cat("\nGPD parameters:\n")
print(evt_params |>
        dplyr::select(symbol, gpd_shape, gpd_scale,
                      gpd_shape_se, gpd_scale_se,
                      fit_status))

cat("\nTail quantile diagnostics:\n")
print(evt_tail_quantiles |>
        dplyr::select(symbol, target_probability,
                      evt_standardised_loss_quantile))

cat("\nTables / data files written:\n")
for (p in table_paths) cat("  - ", p, "\n", sep = "")
cat("\nFigures written:\n")
for (p in figure_paths) cat("  - ", p, "\n", sep = "")

warning_msgs <- character(0)
if (non_finite_count > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0(non_finite_count,
           " non-finite / non-positive sigma row(s) removed.")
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
    paste0("Assets with <1000 valid obs: ",
           paste(low_obs$symbol, collapse = ", "), ".")
  )
}
if (length(low_exc_warned) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Assets with <", min_exceedances_warn, " exceedances: ",
           paste(low_exc_warned, collapse = ", "), ".")
  )
}
if (length(bad_scale_warned) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Bad GPD scale for: ",
           paste(bad_scale_warned, collapse = ", "), ".")
  )
}
if (length(bad_shape_warned) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Bad GPD shape for: ",
           paste(bad_shape_warned, collapse = ", "), ".")
  )
}
if (length(shape_ge_one) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("GPD shape >= 1 (ES instability) for: ",
           paste(shape_ge_one, collapse = ", "), ".")
  )
}
if (length(failed_symbols) > 0) {
  warning_msgs <- c(
    warning_msgs,
    paste0("Failed EVT fits: ",
           paste(failed_symbols, collapse = ", "), ".")
  )
}
if (length(warning_msgs) > 0) {
  cat("\nWarnings:\n")
  for (m in warning_msgs) cat("  - ", m, "\n", sep = "")
} else {
  cat("\nNo warnings.\n")
}
cat("------------------------------------------------------------\n")

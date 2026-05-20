# ----------------------------------------------------------------------------
# utils.R
#
# Purpose:
#   Shared helper functions used across the workflow. Organised into thematic
#   sections. Concrete implementations are added alongside the modelling
#   scripts that depend on them; unused sections remain scaffolded.
# ----------------------------------------------------------------------------


# -- Path / IO helpers -------------------------------------------------------

# Create one or more directories (recursive, silent if already present).
ensure_dir <- function(paths) {
  for (p in paths) {
    if (!dir.exists(p)) {
      dir.create(p, recursive = TRUE, showWarnings = FALSE)
    }
  }
  invisible(paths)
}

# Persist a data frame to both CSV and RDS at a common base path (no extension).
# Returns the two paths invisibly so callers can report them.
write_csv_and_rds <- function(data, base_path) {
  csv_path <- paste0(base_path, ".csv")
  rds_path <- paste0(base_path, ".rds")
  ensure_dir(dirname(base_path))
  readr::write_csv(data, csv_path)
  saveRDS(data, rds_path)
  invisible(list(csv = csv_path, rds = rds_path))
}

# Read a dataset preferring an RDS path, falling back to CSV. Stops with a
# clear error if neither file exists. Returns a list with `data` and `path`
# so callers can report which file was actually consumed.
safe_read_rds_or_csv <- function(rds_path, csv_path) {
  if (file.exists(rds_path)) {
    return(list(data = readRDS(rds_path), path = rds_path))
  }
  if (file.exists(csv_path)) {
    return(list(
      data = readr::read_csv(csv_path, show_col_types = FALSE),
      path = csv_path
    ))
  }
  stop(
    "No input file found. Looked for:\n  - ", rds_path,
    "\n  - ", csv_path,
    call. = FALSE
  )
}

# Save a ggplot to PNG, ensuring the destination directory exists. Returns
# the path invisibly so callers can report it.
save_plot_png <- function(plot, path, width = 9, height = 6, dpi = 150) {
  ensure_dir(dirname(path))
  ggplot2::ggsave(
    filename = path,
    plot     = plot,
    width    = width,
    height   = height,
    dpi      = dpi
  )
  invisible(path)
}


# -- Distributional helpers --------------------------------------------------
# Thin wrappers around PerformanceAnalytics / tseries / FinTS that return
# NA-valued numerics on failure rather than aborting the calling script.
# Useful when computing per-asset diagnostics across a group_by where one
# group should not bring the whole pipeline down.

safe_skewness <- function(x) {
  tryCatch(
    as.numeric(PerformanceAnalytics::skewness(x, method = "moment")),
    error = function(e) NA_real_
  )
}

# Returns *excess* kurtosis (i.e. kurtosis - 3), per the project convention.
safe_kurtosis <- function(x) {
  tryCatch(
    as.numeric(PerformanceAnalytics::kurtosis(x, method = "excess")),
    error = function(e) NA_real_
  )
}

# Jarque-Bera normality test; returns named list(statistic, p_value).
safe_jarque_bera <- function(x) {
  res <- tryCatch(
    tseries::jarque.bera.test(x),
    error = function(e) NULL
  )
  if (is.null(res)) {
    return(list(statistic = NA_real_, p_value = NA_real_))
  }
  list(
    statistic = as.numeric(res$statistic),
    p_value   = as.numeric(res$p.value)
  )
}

# Engle ARCH-LM test; returns named list(statistic, p_value). Default 12 lags.
safe_arch_test <- function(x, lags = 12) {
  res <- tryCatch(
    FinTS::ArchTest(x, lags = lags),
    error = function(e) NULL
  )
  if (is.null(res)) {
    return(list(statistic = NA_real_, p_value = NA_real_))
  }
  list(
    statistic = as.numeric(res$statistic),
    p_value   = as.numeric(res$p.value)
  )
}

# Empirical quantile that returns NA_real_ on failure rather than aborting,
# always drops NA inputs and returns an unnamed numeric. Convenient inside
# tidy pipelines where one bad group should not kill the whole computation.
safe_quantile <- function(x, probs, ...) {
  tryCatch(
    as.numeric(stats::quantile(
      x,
      probs = probs,
      na.rm = TRUE,
      names = FALSE,
      ...
    )),
    error = function(e) NA_real_
  )
}


# -- GARCH helpers -----------------------------------------------------------

# Fit a rugarch GARCH model with hard-error protection. Returns a list with
# `fit` (the ugarchfit object on success, NULL on failure) and `error` (the
# error message on failure, NULL on success). Soft convergence issues (non-
# zero convergence status) come back as a valid fit; the caller should check
# rugarch::convergence(fit) separately.
safe_garch_fit <- function(returns, spec, solver = "hybrid") {
  fit <- tryCatch(
    rugarch::ugarchfit(spec = spec, data = returns, solver = solver),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    return(list(fit = NULL, error = conditionMessage(fit)))
  }
  list(fit = fit, error = NULL)
}


# -- EVT helpers -------------------------------------------------------------

# Fit a Generalised Pareto Distribution via evir::gpd, with hard-error
# protection. Returns list(fit, error) just like safe_garch_fit().
safe_gpd_fit <- function(x, threshold, ...) {
  fit <- tryCatch(
    evir::gpd(data = x, threshold = threshold, ...),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    return(list(fit = NULL, error = conditionMessage(fit)))
  }
  list(fit = fit, error = NULL)
}

# Mean of (x - threshold) over observations where x > threshold.
# Returns NA_real_ if no such observations exist or x is empty/non-finite.
compute_mean_excess <- function(x, threshold) {
  if (length(x) == 0 || is.na(threshold)) return(NA_real_)
  x_finite <- x[is.finite(x)]
  exc <- x_finite[x_finite > threshold] - threshold
  if (length(exc) == 0) return(NA_real_)
  mean(exc)
}

# Peaks-Over-Threshold GPD quantile estimator (McNeil & Frey 2000, eq. 7).
# For target probability p, threshold probability u_prob, threshold u,
# exceedance rate lambda_u, GPD scale beta, GPD shape xi:
#
#   q_p = u + (beta / xi) * (((1 - p) / lambda_u)^(-xi) - 1)   if |xi| > 1e-6
#   q_p = u - beta * log((1 - p) / lambda_u)                   otherwise
#
# Returns NA_real_ unless p > u_prob, lambda_u > 0 and beta > 0.
compute_evt_quantile <- function(p,
                                 threshold_probability,
                                 threshold,
                                 exceedance_rate,
                                 gpd_shape,
                                 gpd_scale) {
  if (anyNA(c(p, threshold_probability, threshold,
              exceedance_rate, gpd_shape, gpd_scale))) {
    return(NA_real_)
  }
  if (p <= threshold_probability) return(NA_real_)
  if (exceedance_rate <= 0)       return(NA_real_)
  if (gpd_scale <= 0)             return(NA_real_)

  ratio <- (1 - p) / exceedance_rate
  if (ratio <= 0) return(NA_real_)

  if (abs(gpd_shape) > 1e-6) {
    threshold + (gpd_scale / gpd_shape) * (ratio^(-gpd_shape) - 1)
  } else {
    threshold - gpd_scale * log(ratio)
  }
}

# Convenience alias matching the variable naming used by 06_var_es_estimation.R
# (so callers can pass `confidence_level` instead of the generic `p`).
compute_evt_std_loss_var <- function(confidence_level,
                                     threshold_probability,
                                     threshold,
                                     exceedance_rate,
                                     gpd_shape,
                                     gpd_scale) {
  compute_evt_quantile(
    p                     = confidence_level,
    threshold_probability = threshold_probability,
    threshold             = threshold,
    exceedance_rate       = exceedance_rate,
    gpd_shape             = gpd_shape,
    gpd_scale             = gpd_scale
  )
}

# GPD Expected Shortfall on the standardised-loss scale.
# Returns NA if any input is NA, if beta <= 0, or if xi >= 1 (ES undefined
# / unstable). Formula: ES = (VaR + beta - xi * u) / (1 - xi).
compute_evt_std_loss_es <- function(evt_std_loss_var,
                                    threshold,
                                    gpd_shape,
                                    gpd_scale) {
  if (anyNA(c(evt_std_loss_var, threshold, gpd_shape, gpd_scale))) {
    return(NA_real_)
  }
  if (gpd_scale <= 0 || gpd_shape >= 1) return(NA_real_)
  (evt_std_loss_var + gpd_scale - gpd_shape * threshold) / (1 - gpd_shape)
}


# -- VaR / ES helpers (return-scale, positive loss threshold) ----------------
# Each function returns list(var = ..., es = ...) for a single (asset,
# confidence_level) combination. NA-safe: returns NA_real_ for either value
# when inputs are insufficient or invalid.

compute_historical_var_es <- function(loss, confidence_level) {
  if (length(loss) == 0 || is.na(confidence_level)) {
    return(list(var = NA_real_, es = NA_real_))
  }
  l <- loss[is.finite(loss)]
  if (length(l) == 0) return(list(var = NA_real_, es = NA_real_))
  v <- as.numeric(stats::quantile(l, probs = confidence_level,
                                  na.rm = TRUE, names = FALSE))
  tail <- l[l >= v]
  e <- if (length(tail) > 0) mean(tail) else NA_real_
  list(var = v, es = e)
}

compute_normal_var_es <- function(log_return, confidence_level) {
  if (length(log_return) == 0 || is.na(confidence_level)) {
    return(list(var = NA_real_, es = NA_real_))
  }
  r <- log_return[is.finite(log_return)]
  if (length(r) < 2L) return(list(var = NA_real_, es = NA_real_))
  mu    <- mean(r)
  sigma <- stats::sd(r)
  if (!is.finite(sigma) || sigma <= 0) {
    return(list(var = NA_real_, es = NA_real_))
  }
  z <- stats::qnorm(confidence_level)
  v <- -mu + sigma * z
  e <- -mu + sigma * stats::dnorm(z) / (1 - confidence_level)
  list(var = v, es = e)
}

compute_garch_var_es <- function(latest_conditional_mean,
                                 latest_conditional_volatility,
                                 confidence_level) {
  if (anyNA(c(latest_conditional_mean,
              latest_conditional_volatility,
              confidence_level))) {
    return(list(var = NA_real_, es = NA_real_))
  }
  if (!is.finite(latest_conditional_volatility) ||
      latest_conditional_volatility <= 0) {
    return(list(var = NA_real_, es = NA_real_))
  }
  z <- stats::qnorm(confidence_level)
  v <- -latest_conditional_mean + latest_conditional_volatility * z
  e <- -latest_conditional_mean +
       latest_conditional_volatility * stats::dnorm(z) / (1 - confidence_level)
  list(var = v, es = e)
}


# -- Backtesting helpers -----------------------------------------------------

# Rolling Historical VaR using *prior* `window` losses only (i.e. the value
# at index i depends on indices i-window..i-1, not including i). Returns an
# NA-padded vector the same length as `loss`.
compute_rolling_historical_var <- function(loss, window, confidence_level) {
  n <- length(loss)
  if (!is.finite(window) || window < 1L) return(rep(NA_real_, n))
  if (n < window + 1L)                    return(rep(NA_real_, n))
  q_series <- zoo::rollapplyr(
    data  = loss,
    width = window,
    FUN   = function(v) as.numeric(stats::quantile(
              v, probs = confidence_level,
              na.rm = TRUE, names = FALSE
            )),
    fill  = NA_real_
  )
  dplyr::lag(as.numeric(q_series), n = 1L)
}

# Rolling Normal VaR using *prior* `window` log-returns only.
compute_rolling_normal_var <- function(log_return, window, confidence_level) {
  n <- length(log_return)
  if (!is.finite(window) || window < 1L) return(rep(NA_real_, n))
  if (n < window + 1L)                    return(rep(NA_real_, n))
  mu_series <- zoo::rollapplyr(log_return, width = window,
                               FUN = mean,     fill = NA_real_)
  sd_series <- zoo::rollapplyr(log_return, width = window,
                               FUN = stats::sd, fill = NA_real_)
  mu_lag <- dplyr::lag(as.numeric(mu_series), n = 1L)
  sd_lag <- dplyr::lag(as.numeric(sd_series), n = 1L)
  -mu_lag + sd_lag * stats::qnorm(confidence_level)
}

# Scalar `x * log(p)` with the conventions:
#   - x = 0  -> 0 (regardless of p; 0*log(0) treated as 0)
#   - NA in either input -> NA
#   - p out of (0, 1) -> NA
safe_x_log_p <- function(x, p) {
  if (is.na(x) || is.na(p)) return(NA_real_)
  if (x == 0)                return(0)
  if (p <= 0 || p >= 1)      return(NA_real_)
  x * log(p)
}

# Bernoulli log-likelihood for k_pos successes and k_neg failures with
# probability p. Robust to boundary p in {0, 1} where the MLE may sit:
#   - p = 0 is consistent only with k_pos = 0; otherwise -Inf
#   - p = 1 is consistent only with k_neg = 0; otherwise -Inf
#   - k_pos = 0 and k_neg = 0 returns 0 (no data, no contribution)
safe_binary_log_likelihood <- function(k_pos, k_neg, p) {
  if (is.na(k_pos) || is.na(k_neg)) return(NA_real_)
  total <- k_pos + k_neg
  if (total == 0L)                  return(0)
  if (is.na(p) || p < 0 || p > 1)   return(NA_real_)
  if (p == 0) {
    if (k_pos > 0) return(-Inf)
    return(0)
  }
  if (p == 1) {
    if (k_neg > 0) return(-Inf)
    return(0)
  }
  k_pos * log(p) + k_neg * log(1 - p)
}

# Kupiec unconditional-coverage test. Returns list(lr, p_value).
safe_kupiec_test <- function(n_backtest, n_violations, alpha) {
  na_res <- list(lr = NA_real_, p_value = NA_real_)
  if (anyNA(c(n_backtest, n_violations, alpha))) return(na_res)
  if (n_backtest <= 0)                            return(na_res)
  if (alpha <= 0 || alpha >= 1)                   return(na_res)

  k_pos <- n_violations
  k_neg <- n_backtest - n_violations
  phat  <- k_pos / n_backtest

  ll_h0  <- safe_binary_log_likelihood(k_pos, k_neg, alpha)
  ll_mle <- safe_binary_log_likelihood(k_pos, k_neg, phat)

  if (is.na(ll_h0) || is.na(ll_mle)) return(na_res)
  if (!is.finite(ll_h0) || !is.finite(ll_mle)) return(na_res)

  lr <- -2 * (ll_h0 - ll_mle)
  if (!is.finite(lr) || lr < 0) lr <- 0
  list(lr = lr, p_value = 1 - stats::pchisq(lr, df = 1))
}

# -- Report-output helpers --------------------------------------------------

# Classify a column for report-ready rounding (used by round_report_table).
# Returns one of: "integer", "p_value", "ratio", "default".
classify_report_column <- function(name) {
  integer_names <- c(
    "n", "n00", "n01", "n10", "n11",
    "n_obs", "n_returns", "n_prices", "n_exceedances",
    "n_backtest", "actual_violations", "loss_rank", "exceedance_rank",
    "missing_return_count", "model_rank",
    "var_rank_desc", "es_rank_desc",
    "convergence_status"
  )
  if (name %in% integer_names || grepl("^n_", name)) return("integer")
  if (grepl("p_value", name, ignore.case = TRUE)) return("p_value")
  if (grepl("ratio|rank$", name, ignore.case = TRUE)) return("ratio")
  "default"
}

# Round numeric columns in `data` according to report conventions:
#   integer columns -> integer
#   p-value columns -> 4 dp
#   ratio columns   -> 3 dp
#   everything else -> default_decimals (6 dp)
# Non-numeric columns are passed through unchanged. Logical columns are
# preserved as-is so reject flags remain TRUE/FALSE.
round_report_table <- function(data, default_decimals = 6L) {
  for (col in names(data)) {
    x <- data[[col]]
    if (!is.numeric(x)) next
    cls <- classify_report_column(col)
    data[[col]] <- switch(
      cls,
      integer = suppressWarnings(as.integer(round(x))),
      p_value = round(x, 4),
      ratio   = round(x, 3),
      round(x, default_decimals)
    )
  }
  data
}

# Save a report-ready table as both RDS (raw values) and CSV (rounded per
# report conventions). Returns the two paths invisibly.
save_report_table <- function(data, name,
                              output_dir = "outputs/tables/report_ready") {
  ensure_dir(output_dir)
  rds_path <- file.path(output_dir, paste0(name, ".rds"))
  csv_path <- file.path(output_dir, paste0(name, ".csv"))
  saveRDS(data, rds_path)
  readr::write_csv(round_report_table(data), csv_path)
  invisible(list(csv = csv_path, rds = rds_path))
}

# Save a ggplot to outputs/figures (or another directory) with report-ready
# dimensions and DPI.
save_report_plot <- function(plot, filename,
                             width = 12, height = 8, dpi = 300,
                             output_dir = "outputs/figures") {
  ensure_dir(output_dir)
  full_path <- file.path(output_dir, filename)
  ggplot2::ggsave(
    filename = full_path,
    plot     = plot,
    width    = width, height = height, dpi = dpi
  )
  invisible(full_path)
}

# Build a one-row tibble describing the file-system status of a single
# expected output. Used to build the output inventory.
file_status_row <- function(path, output_type) {
  exists_ <- file.exists(path)
  size_   <- if (exists_) as.integer(file.info(path)$size)  else NA_integer_
  mtime_  <- if (exists_) file.info(path)$mtime              else as.POSIXct(NA)
  tibble::tibble(
    output_type     = output_type,
    file_path       = path,
    exists          = exists_,
    file_size_bytes = size_,
    last_modified   = mtime_,
    status          = if (exists_) "present" else "missing"
  )
}

# Build a full output inventory from a list of (path, type) specs.
# `specs` should be a tibble or list with columns/elements `file_path`
# and `output_type`.
build_output_inventory <- function(specs) {
  if (is.data.frame(specs)) {
    purrr::map2_dfr(
      specs$file_path, specs$output_type,
      function(p, t) file_status_row(p, t)
    )
  } else {
    purrr::map_dfr(specs, function(s) file_status_row(s$path, s$type))
  }
}


# Christoffersen (1998) independence test. `violations` is a logical /
# 0-1 vector ordered in time. Returns the transition counts, transition
# probabilities, LR statistic and p-value.
safe_christoffersen_independence_test <- function(violations) {
  empty_res <- list(
    n00 = NA_integer_, n01 = NA_integer_,
    n10 = NA_integer_, n11 = NA_integer_,
    pi01 = NA_real_,  pi11 = NA_real_,  pi = NA_real_,
    lr = NA_real_,    p_value = NA_real_
  )
  if (length(violations) < 2L) return(empty_res)
  v <- as.integer(violations)
  v <- v[!is.na(v)]
  if (length(v) < 2L) return(empty_res)

  prev_v <- v[-length(v)]
  curr_v <- v[-1L]

  n00 <- as.integer(sum(prev_v == 0L & curr_v == 0L))
  n01 <- as.integer(sum(prev_v == 0L & curr_v == 1L))
  n10 <- as.integer(sum(prev_v == 1L & curr_v == 0L))
  n11 <- as.integer(sum(prev_v == 1L & curr_v == 1L))

  total <- n00 + n01 + n10 + n11
  if (total == 0L) {
    return(list(n00 = n00, n01 = n01, n10 = n10, n11 = n11,
                pi01 = NA_real_, pi11 = NA_real_, pi = NA_real_,
                lr = NA_real_, p_value = NA_real_))
  }

  denom0 <- n00 + n01
  denom1 <- n10 + n11
  pi01 <- if (denom0 > 0L) n01 / denom0 else NA_real_
  pi11 <- if (denom1 > 0L) n11 / denom1 else NA_real_
  pi_  <- (n01 + n11) / total

  ll0 <- safe_binary_log_likelihood(n01 + n11, n00 + n10, pi_)
  ll1 <- safe_binary_log_likelihood(n01, n00, pi01) +
         safe_binary_log_likelihood(n11, n10, pi11)

  if (is.na(ll0) || is.na(ll1) || !is.finite(ll0) || !is.finite(ll1)) {
    return(list(n00 = n00, n01 = n01, n10 = n10, n11 = n11,
                pi01 = pi01, pi11 = pi11, pi = pi_,
                lr = NA_real_, p_value = NA_real_))
  }

  lr <- -2 * (ll0 - ll1)
  if (!is.finite(lr) || lr < 0) lr <- 0
  list(n00 = n00, n01 = n01, n10 = n10, n11 = n11,
       pi01 = pi01, pi11 = pi11, pi = pi_,
       lr = lr, p_value = 1 - stats::pchisq(lr, df = 1))
}

# -- Data validation helpers -------------------------------------------------

# Stop with an informative error if `data` is missing any of `required_cols`.
check_required_columns <- function(data, required_cols) {
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

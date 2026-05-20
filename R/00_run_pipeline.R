# ----------------------------------------------------------------------------
# 00_run_pipeline.R
#
# Purpose:
#   End-to-end pipeline runner. Executes every analytical script in the
#   project, in order, each in a fresh R subprocess via `Rscript`. Stops on
#   the first failed stage and reports per-stage timing.
#
#   Recommended invocation (from the repository root):
#       Rscript R/00_run_pipeline.R
#
#   Each stage is run with `system2()` so the script gets a clean R session
#   per stage so package state from one script cannot bleed into the next,
#   and renv's project library is picked up from the project .Rprofile.
# ----------------------------------------------------------------------------

pipeline_scripts <- c(
  "R/01_download_prices.R",
  "R/02_compute_returns.R",
  "R/03_tail_diagnostics.R",
  "R/04_baseline_var.R",
  "R/04_garch_model.R",
  "R/05_evt_model.R",
  "R/06_var_es_estimation.R",
  "R/07_backtesting.R",
  "R/08_generate_outputs.R"
)

# Find Rscript matching the currently running R.
rscript_path <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") {
  rscript_path <- paste0(rscript_path, ".exe")
}
if (!file.exists(rscript_path)) {
  # Fall back to plain `Rscript` on PATH.
  rscript_path <- "Rscript"
}

format_secs <- function(secs) {
  if (secs < 60)   return(sprintf("%.1fs", secs))
  if (secs < 3600) return(sprintf("%dm %ds", as.integer(secs %/% 60),
                                            as.integer(round(secs %% 60))))
  sprintf("%dh %dm", as.integer(secs %/% 3600),
                     as.integer(round((secs %% 3600) / 60)))
}

cat(strrep("=", 70), "\n", sep = "")
cat("Market Tail Risk Modelling with GARCH-EVT in R - pipeline runner\n")
cat(strrep("=", 70), "\n", sep = "")
cat("Project root  : ", getwd(),       "\n", sep = "")
cat("R version     : ", as.character(getRversion()), "\n", sep = "")
cat("Rscript       : ", rscript_path,  "\n", sep = "")
cat("Stages        : ", length(pipeline_scripts), "\n\n", sep = "")

# Pre-flight: confirm every script exists before starting.
missing_scripts <- pipeline_scripts[!file.exists(pipeline_scripts)]
if (length(missing_scripts) > 0) {
  stop("Cannot start pipeline; missing scripts:\n  ",
       paste(missing_scripts, collapse = "\n  "),
       call. = FALSE)
}

pipeline_start <- Sys.time()
cat("Pipeline started: ", format(pipeline_start, "%Y-%m-%d %H:%M:%S"),
    "\n\n", sep = "")

stage_results <- vector("list", length(pipeline_scripts))

for (i in seq_along(pipeline_scripts)) {
  script <- pipeline_scripts[i]
  cat(strrep("-", 70), "\n", sep = "")
  cat("Stage ", i, "/", length(pipeline_scripts), " : ", script, "\n", sep = "")
  cat("  started : ", format(Sys.time(), "%H:%M:%S"), "\n", sep = "")

  t0 <- Sys.time()
  exit_code <- tryCatch(
    system2(rscript_path, args = script, stdout = "", stderr = ""),
    error = function(e) -1L
  )
  t1 <- Sys.time()
  elapsed <- as.numeric(difftime(t1, t0, units = "secs"))

  stage_results[[i]] <- list(
    script     = script,
    exit_code  = exit_code,
    elapsed_s  = elapsed
  )

  cat("  finished: ", format(t1, "%H:%M:%S"),
      "   (", format_secs(elapsed), ", exit ", exit_code, ")\n", sep = "")

  if (exit_code != 0L) {
    cat("\n")
    cat("*** Pipeline FAILED at stage ", i, ": ", script,
        " (exit code ", exit_code, ") ***\n", sep = "")
    cat("    Re-run that stage standalone with: Rscript ", script,
        "\n", sep = "")
    quit(status = exit_code, save = "no")
  }
}

pipeline_end <- Sys.time()
total_s <- as.numeric(difftime(pipeline_end, pipeline_start, units = "secs"))

cat("\n")
cat(strrep("=", 70), "\n", sep = "")
cat("PIPELINE SUCCEEDED\n")
cat(strrep("=", 70), "\n", sep = "")
cat("Started   : ", format(pipeline_start, "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
cat("Finished  : ", format(pipeline_end,   "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
cat("Total     : ", format_secs(total_s), "\n", sep = "")
cat("Stages    : ", length(pipeline_scripts), " / ",
    length(pipeline_scripts), " completed\n", sep = "")

cat("\nPer-stage timing:\n")
for (r in stage_results) {
  cat(sprintf("  %-30s %s\n", r$script, format_secs(r$elapsed_s)))
}

cat("\nNext steps:\n")
cat("  - Validate outputs : Rscript R/09_validate_outputs.R\n")
cat("  - Render report    : quarto render report/market_tail_risk_garch_evt.qmd --to html\n")

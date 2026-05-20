# Makefile - convenience targets for the GARCH-EVT tail-risk pipeline.
#
# All targets are run from the repository root.
# Use real tabs (not spaces) for command indentation.

RSCRIPT ?= Rscript
QUARTO  ?= quarto

REPORT_QMD := report/market_tail_risk_garch_evt.qmd

.PHONY: help pipeline validate report report-pdf all clean-outputs

help:
	@echo "Available targets:"
	@echo "  pipeline     Run the full analytical pipeline (01..08)"
	@echo "  validate     Run R/09_validate_outputs.R"
	@echo "  report       Render the Quarto report to HTML"
	@echo "  report-pdf   Render the Quarto report to PDF (needs TinyTeX)"
	@echo "  all          pipeline -> validate -> report -> validate"
	@echo "  clean-outputs  Delete generated outputs (keeps .gitkeep files)"

pipeline:
	$(RSCRIPT) R/00_run_pipeline.R

validate:
	$(RSCRIPT) R/09_validate_outputs.R

report:
	$(QUARTO) render $(REPORT_QMD) --to html

report-pdf:
	$(QUARTO) render $(REPORT_QMD) --to pdf

all:
	$(RSCRIPT) R/00_run_pipeline.R
	$(RSCRIPT) R/09_validate_outputs.R
	$(QUARTO) render $(REPORT_QMD) --to html
	$(RSCRIPT) R/09_validate_outputs.R

clean-outputs:
	@echo "Removing generated outputs (keeping .gitkeep)..."
	@find outputs data/raw data/processed -type f ! -name '.gitkeep' -delete 2>/dev/null || true
	@find report -maxdepth 1 -type f \( -name '*.html' -o -name '*.pdf' \) -delete 2>/dev/null || true
	@echo "Done."

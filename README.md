# Market Tail Risk Modelling with GARCH-EVT in R

This project looks at extreme downside risk in Australian equity markets, with the goal of comparing standard Value-at-Risk models with a more advanced GARCH-EVT approach. This project asks whether a model that accounts for changing volatility and extreme market moves does a better job of estimating large losses.


## Research Question

How well does a GARCH-EVT model estimate extreme downside risk compared with standard VaR approaches for Australian equity returns?

## Assets Analysed

The project uses daily adjusted closing prices over a 10-year sample period from 2015 to 2024 for the following Australian equity market assets:

| Asset | Yahoo Finance Symbol |
| --- | --- |
| ASX 200 Index | `^AXJO` |
| Commonwealth Bank | `CBA.AX` |
| BHP Group | `BHP.AX` |


## Key Findings

* GARCH-EVT is the best-calibrated 99% VaR model for all three assets. Violation ratios fall in the 0.84–1.18 band, and neither the Kupiec unconditional-coverage test nor the Christoffersen independence test rejects at the 5% level.
* Simpler models systematically understate the 99% tail. Normal and pure-GARCH violation ratios reach 1.6–2.8, both heavily rejected by Kupiec.
* At 95% the four models are comparable. GARCH wins on the single-name stocks (BHP, CBA), Normal narrowly wins on the index (^AXJO).
* Combining time-varying volatility (GARCH) with an explicit tail estimator (EVT) materially improves deep-tail risk estimation.


## Functions

1. Downloads 2015–2024 daily prices and computes log returns and losses.
2. Reviews the return behaviour of each asset (skewness, kurtosis, ARCH-LM, rolling volatility).
3. Estimates VaR and Expected Shortfall at 95% and 99% under four models: Historical, Normal, GARCH(1,1)-std, and GARCH-EVT (GPD on standardised residuals).
4. Backtests every VaR series with Kupiec and Christoffersen tests.
5. Renders a Quarto report (HTML and PDF) with all tables, figures, and diagnostics.


## Limitations

* The analysis uses only three return series: one broad index and two large-cap stocks, so the findings should be interpreted cautiously.
* The analysis uses daily data, so intra-day risk dynamics are outside the scope of the study.
* The EVT threshold is fixed at the 95th percentile of standardised residual losses for every asset, with no formal threshold sensitivity analysis.
* The GARCH-EVT backtest uses fixed EVT parameters that are fitted once on the full standardised-residual sample, rather than re-fitted on each backtest day.
* This fixed-EVT approach introduces a mild form of look-ahead bias, which is documented in the report.
* The results are subject to model risk from the GARCH(1,1) volatility specification and the GPD tail specification.
* Alternative GARCH variants or tail-distribution assumptions may produce different VaR and ES estimates.
* Transaction costs, liquidity risk, intra-day risk, and counterparty risk are outside the scope of the analysis.

## Recommendations

* Future work should use rolling EVT estimation by re-fitting the GPD parameters each day to remove the fixed-EVT look-ahead issue.
* Asymmetric GARCH models such as EGARCH and GJR-GARCH should be tested to capture leverage effects in equity returns.
* Student-t innovation VaR and ES should be estimated for the pure GARCH branch to assess how much of the GARCH-EVT improvement comes from EVT rather than from relaxing the Normality assumption.
* The empirical sample should be expanded to include a broader Australian equity universe, such as sector portfolios or ASX 200 constituents.
* Stress-period subsample analysis should be conducted for major market disruptions, such as the 2020 COVID-19 drawdown.
* Bootstrap uncertainty intervals should be added around the deepest-tail VaR and ES estimates to quantify estimation uncertainty.


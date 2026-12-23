# ARIMA and interrupted time series: validation

Checks of `aw_arima()`, `aw_arima_select()` ([`r/R/arima.R`](../../r/R/arima.R)) and `aw_its()`
([`r/R/its.R`](../../r/R/its.R)) beyond the unit tests, for [ADR-0020](../../docs/adr/0020-arima.md) and
[ADR-0021](../../docs/adr/0021-interrupted-time-series.md).

- [`likelihood.R`](likelihood.R) fits 12 kinds of models to 27 series that ship with R with `aw_arima()` and with
  `stats::arima()`, and calculates the exact log-likelihood of both results from the covariance matrix of the whole
  series. It lists every model for which `arima()` stops with an error, reports a log-likelihood that is not that of its
  coefficients, or stops below the maximum, with the default start of its filter and with the one that R's help page
  recommends near unit roots. Output: [`likelihood.log`](likelihood.log).
- [`differences.R`](differences.R) simulates stable and wandering series and shows how often the likelihood and the KPSS
  test take a difference, and how large the errors of the forecasts are. Output: [`differences.log`](differences.log).
- [`select.R`](select.R) compares the model that `aw_arima_select()` finds with that of the complete search of
  `auto.arima()` on 12 series that ship with R, given the same differences. Output: [`select.log`](select.log).
- [`forecast-test.R`](forecast-test.R) shows how often the usual test of two forecasts and that of
  `aw_forecast_check()` find a difference between equally good forecasts that share their periods, and what the
  difference means for whole calls. Output: [`forecast-test.log`](forecast-test.log).
- [`its-level.R`](its-level.R) shows how often `aw_its()`, least squares, Newey-West standard errors and `arima()` find a
  change in series without one; how `aw_its()` does with wrong error models and a change that is not in the middle; how
  often it finds an effect of the size it calls detectable; and how often its test of the earlier course rejects a line.
  Output: [`its-level.log`](its-level.log).
- [`its-checks.R`](its-checks.R) shows what the checks of `aw_its()` add: how often its verdict reports a change that is
  not there, how often such a report survives the other choices, what this costs when there is a change, and whether the
  verdict notices a change at another time. Output: [`its-checks.log`](its-checks.log).

Run from the repository root, for example `Rscript research/arima/likelihood.R` (`its-level.R` needs the package
sandwich, `select.R` the package forecast, all an installed `arwad`).

The agreement with the multivariate normal distribution, with `arima()` where it is exact, with `nlme::gls()`, and the
hard cases are in the unit tests, [`test-arima.R`](../../r/tests/testthat/test-arima.R) and
[`test-its.R`](../../r/tests/testthat/test-its.R).

# ADR-0020: ARIMA models at the maximum of the exact likelihood

**Status:** Accepted, 23 December 2026 · **Functions:** `aw_arima()`, `aw_arima_select()`, `aw_forecast_check()` in [`r/R/arima.R`](../../r/R/arima.R) · **Tests:** [`test-arima.R`](../../r/tests/testthat/test-arima.R) · **Data:** [`research/arima/`](../../research/arima/README.md)

## Context

`stats::arima()` is the reference for ARIMA models in R, and `auto.arima()` of the forecast package chooses among its results. Our gate asks an engine to match its reference within 1e-9 ([ADR-0004](0004-numerical-equivalence-gate.md)). For ARIMA the reference is not always right, so the first question was what to match.

We fitted 12 kinds of models to 27 series that ship with R, 245 models in all, and calculated the exact likelihood a third way: from the covariance matrix of the whole series, written out and factored by `chol()` ([script](../../research/arima/likelihood.R), [log](../../research/arima/likelihood.log)).

- `arima()` stopped with an error for 8 of them.
- For 16 it reported a log-likelihood that is not the one of its own coefficients. Its help page says why this can happen: values with a Kalman gain of at least 10,000 are left out of the likelihood. The rule is meant for the first values of differenced series, but close to a unit root it also meets stationary models. For the logarithm of `UKgas` and the model (2,0,0)(1,0,0) it reports 77.03 where the exact value is 59.68, and the maximum is 70.29. A comparison by AIC then prefers the wrong model.
- For 47 it stopped more than 0.01 below the maximum, for 35 more than 1 below. The likelihood of models with autoregressive and moving-average terms has several peaks, and `arima()` climbs one.
- For 189 both functions agree. `arima()` never found more than `aw_arima()`.

The other start of the filter, which R's help page recommends near unit roots (`SSinit = "Rossignol2011"`), changes little: 7 errors, 17 wrong log-likelihoods, 48 below the maximum.

Most of the trouble is with models that do not suit the series, such as a stationary model for a series with a trend. But that is what a search among many models meets all the time.

## Decision

1. **The exact likelihood of the differenced series**, the definition in `arima()`'s help page. The form is that of Newbold (1974) and Ljung and Box (1979): the innovations that start from zeros, corrected by the contribution of the past, whose covariance matrix has the size of the largest lag. It needs no Kalman filter, no diffuse prior and no tolerance, and it holds up to a unit root.
2. **Regressors and the mean** are estimated by generalised least squares inside the likelihood. **Missing values** are marks: a regressor that is 1 at one position and 0 elsewhere, integrated out of the likelihood. The result is the exact likelihood of the values that are there, and the marks' coefficients are the best guesses for the others. `method = "REML"` integrates all regressors out.
3. **Pure autoregressions** have a faster form: the sums of squares of the innovations follow from the products of the series and its lags (Box and Jenkins, 1976, appendix A7.5), which are calculated once. Where these sums cancel to less than a millionth of their terms, and for the final result, the engine uses the first form.
4. **The maximum, not a peak.** The parameters are the partial autocorrelations on the scale of the inverse hyperbolic tangent, so that every point is a stationary and invertible model. Up to 250 points spread evenly are evaluated, and up to 20 of them followed to the top. When another peak is less than 0.5 lower, the printed result shows its coefficients: the series does not settle them.
5. **Standard errors** from the second derivatives of the exact likelihood. Coefficients at a unit root have none.
6. **Forecasts** give a mark to each future value. Its variance is that of the forecast error, and includes the uncertainty of the mean, the drift and the regression coefficients, which `predict()` for `arima()` leaves out.
7. **The number of differences is chosen by the likelihood too.** Models with and without a difference cannot be compared by their likelihood, it is usually said, because they describe different data; so a unit-root test decides first. But a model of the values with an unknown mean implies a model of the changes, with a moving-average unit root, and its likelihood is the one with the mean integrated out (Harville, 1974). So both are models of the same changes, and the smaller AICc decides. The restricted likelihood behaves regularly at the unit root, unlike the least-squares estimate behind the Dickey-Fuller tests (Chen and Deo, 2009). `print()` shows both values and says when the series hardly tells.
8. **Every model is estimated.** `aw_arima_select()` compares all orders up to the limits, each started from the solutions of the models with one term less, so that a larger model never fits worse. The seasonal difference follows the strength of the season (Wang, Smith and Hyndman, 2006), as in `auto.arima()`.
9. **The conclusion check** for a forecast is `aw_forecast_check()`: does the model forecast better than repeating the last value, or last year's? It estimates the model again at each origin and tests the difference of the mean absolute errors (Diebold and Mariano, 1995). Forecasts made at neighbouring times are for almost the same periods, so their errors are alike; the test uses the variance of Coroneo and Iacone (2020) and the distribution for differences that are means over the same number of independent periods, calculated with the integral of Imhof (1961). This is exact for normal errors of equal size in all periods; the simulations below use heavy tails and whole calls of the function. The next section says why the usual form is not good enough.

## Simulation: to difference or not

600 series per number ([script](../../research/arima/differences.R), [log](../../research/arima/differences.log)); the share that gets a difference. The first five kinds are stable and need none, the last four need one. The KPSS test uses the lags of `auto.arima()`.

| Series | 40 values: KPSS | likelihood | 100 values: KPSS | likelihood | 200 values: KPSS | likelihood |
|---|---:|---:|---:|---:|---:|---:|
| AR(1), 0.5 | 20% | 11% | 13% | 6% | 14% | 5% |
| AR(1), 0.8 | 48% | 44% | 36% | 8% | 31% | 5% |
| AR(1), 0.9 | 63% | 70% | 62% | 27% | 61% | 8% |
| AR(1), 0.95 | 74% | 80% | 81% | 59% | 82% | 26% |
| ARMA(1,1), 0.9 and -0.5 | 50% | 57% | 59% | 45% | 54% | 12% |
| random walk | 82% | 88% | 94% | 89% | 95% | 87% |
| sums of an MA(1), -0.4 | 78% | 81% | 91% | 89% | 96% | 87% |
| sums of an MA(1), -0.8 | 45% | 47% | 78% | 86% | 94% | 90% |
| sums of an AR(1), 0.5 | 88% | 91% | 93% | 86% | 97% | 87% |

With 100 values and more, the likelihood takes a needless difference far less often. It misses a needed one a little more often: with 200 values in 10% to 13% of the series, the test in 3% to 6%. With 40 values, neither tells a slow return to the mean from a random walk.

The forecasts are about equally good. Averaged over all lines, the mean absolute error 1 to 10 periods ahead was 1.015 times that of the right choice with the likelihood and 1.017 times with the KPSS test. The choice matters for what the model says about the series: whether it returns to a mean, and how wide the intervals become far ahead.

## Simulation: the comparison of two forecasts

The usual form of the test, with the correction of Harvey, Leybourne and Newbold (1997), finds a difference that is not there far more often than 5% when the forecasts reach several periods ahead and the series is not very long. 4,000 comparisons of equally good forecasts per number; the forecasts are made at k times, each for the next h periods ([script](../../research/arima/forecast-test.R), [log](../../research/arima/forecast-test.log)).

| k / h | h = 3: usual | ours | h = 4: usual | ours | h = 12: usual | ours | h = 52: usual | ours |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | | | 19.6% | 4.4% | 25.8% | 4.3% | 27.8% | 5.2% |
| 3 | 13.6% | 4.2% | 16.6% | 4.5% | 19.9% | 4.9% | 22.2% | 5.4% |
| 5 | 10.4% | 5.3% | 11.6% | 4.4% | 15.0% | 5.0% | 14.9% | 4.6% |
| 10 | 8.0% | 5.1% | 8.0% | 4.7% | 9.1% | 5.0% | | |
| 20 | 6.3% | 4.9% | 6.7% | 4.8% | 7.2% | 5.0% | | |

The price is power: for a real gain, an autoregression with a coefficient of 0.5 against the last value, `aw_forecast_check()` now finds it in 35% instead of 50% of series of 60 values 1 to 3 periods ahead, in 50% instead of 91% of series of 120 values 1 to 12 periods ahead, and in 81% instead of 72% of series of 200 values one period ahead. The first version of this decision used the usual form. The independent review found that its correction fails when there are fewer forecasts than periods ahead, and the simulation that followed showed the rest.

## Equivalence

- The likelihood at given parameters equals that of the multivariate normal distribution within 1e-9 per value on 60 random models with regressors and missing values, ordinary and restricted. The covariance matrix comes from `ARMAacf()`.
- At the maximum of the 245 models above, the log-likelihood is within 1.3e-7 of the independent value. Where a root reaches the unit circle, the covariance matrix is almost singular and rounding costs digits: the largest error that we found, measured with 60-digit arithmetic, is 1.2e-5.
- Native code and GNU R give the same bits, and the fast form for autoregressions the values of the first form within 1e-9.
- Against `arima()` where it is exact, the log-likelihoods agree within 1e-6 and the coefficients within a thousandth of their standard errors. This is a tolerance on purpose: two searches end within a small distance of the same maximum, and the distance is not a property of the likelihood. The gate of 1e-9 holds for the likelihood itself.
- REML gives the estimates of `nlme::gls()` with `corARMA()`.
- Forecasts and their standard errors equal those from the full covariance matrix within 1e-8, with regressors, with a drift and with seasonal differences.
- With the same differences, `aw_arima_select()` finds the model of `auto.arima()`'s complete search (without its shortcuts) for 11 of 12 series that ship with R, and for the logarithm of `UKgas` one whose AICc is 0.5 smaller ([script](../../research/arima/select.R), [log](../../research/arima/select.log)).
- The p-values of the comparison of forecasts equal those of the t distribution for one period ahead within 1e-8, and the shares in a simulation for overlapping forecasts within its error.

## Clean-room record

Sources: the papers cited here, the help pages of `arima()`, `KalmanLike()`, `predict()` and `auto.arima()`, and what these functions return. No source code of R, forecast, tseries, urca or nlme was read.

## Consequences

- A search over models can trust each likelihood, and a model that `arima()` cannot fit no longer drops out of the comparison.
- The result has class `"Arima"`, so `residuals()`, `tsdiag()`, `AIC()` and `confint()` work.
- The engine estimates many series in one call, which carries the bootstrap of [ADR-0021](0021-interrupted-time-series.md).
- We found the errors of `arima()` by calculation from its output. They are not reported upstream yet.

## References

- Box, G. E. P., & Jenkins, G. M. (1976). *Time series analysis: Forecasting and control* (rev. ed.). Holden-Day.
- Chen, W. W., & Deo, R. S. (2009). The restricted likelihood ratio test at the boundary in autoregressive series. *Journal of Time Series Analysis*, 30(6), 618-630.
- Coroneo, L., & Iacone, F. (2020). Comparing predictive accuracy in small samples using fixed-smoothing asymptotics. *Journal of Applied Econometrics*, 35(4), 391-409.
- Diebold, F. X., & Mariano, R. S. (1995). Comparing predictive accuracy. *Journal of Business & Economic Statistics*, 13(3), 253-263.
- Harvey, D., Leybourne, S., & Newbold, P. (1997). Testing the equality of prediction mean squared errors. *International Journal of Forecasting*, 13(2), 281-291.
- Harville, D. A. (1974). Bayesian inference for variance components using only error contrasts. *Biometrika*, 61(2), 383-385.
- Hyndman, R. J., & Khandakar, Y. (2008). Automatic time series forecasting: The forecast package for R. *Journal of Statistical Software*, 27(3), 1-22.
- Imhof, J. P. (1961). Computing the distribution of quadratic forms in normal variables. *Biometrika*, 48(3-4), 419-426.
- Kwiatkowski, D., Phillips, P. C. B., Schmidt, P., & Shin, Y. (1992). Testing the null hypothesis of stationarity against the alternative of a unit root. *Journal of Econometrics*, 54(1-3), 159-178.
- Ljung, G. M., & Box, G. E. P. (1979). The likelihood function of stationary autoregressive-moving average models. *Biometrika*, 66(2), 265-270.
- Newbold, P. (1974). The exact likelihood function for a mixed autoregressive-moving average process. *Biometrika*, 61(3), 423-426.
- Wang, X., Smith, K., & Hyndman, R. (2006). Characteristic-based clustering for time series data. *Data Mining and Knowledge Discovery*, 13(3), 335-364.

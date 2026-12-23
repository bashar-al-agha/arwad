# ADR-0022: GARCH models with tests that hold, and estimates at a real peak

**Status:** Accepted, 24 December 2026 · **Functions:** `aw_garch()`, `aw_garch_check()` in [`r/R/garch.R`](../../r/R/garch.R) · **Tests:** [`test-garch.R`](../../r/tests/testthat/test-garch.R) · **Data:** [`research/garch/`](../../research/garch/README.md)

## Context

Prices, returns and demand have calm and restless times. GARCH models (Bollerslev, 1986) describe how the variance moves; in GJR-GARCH (Glosten, Jagannathan and Runkle, 1993) and EGARCH (Nelson, 1991) falls can count more than rises. Studies ask these models questions about effects: does a fall raise the volatility more than a rise, is risk rewarded (Engle, Lilien and Robins, 1987), did a new rule calm the market? Three things stand in the way of right answers.

**Programs differ.** McCullough and Renfro (1999) compared seven programs with a published benchmark, Hill and McCullough (2019) three R packages; the results depend on the program. For models with asymmetry, Charles and Darné (2019) found that eight programs with their default settings give different estimates and above all different t ratios.

**The usual test finds effects that are not there.** We simulated 1,000 series without any effect for each case and divided the estimates by their robust standard errors, as studies do ([script](../../research/garch/tests.R), [log](../../research/garch/tests.log)). Shares found at the 5% level:

| Question | usual test, 500 values | 1,000 | 2,000 | `aw_garch()`, 500 values | 1,000 | 2,000 |
|---|---|---|---|---|---|---|
| asymmetry, GJR, normal likelihood | 9.4 to 17.0 | 5.4 to 10.8 | 5.1 to 7.7 | 5.9 to 8.7 | 5.1 to 5.5 | 4.3 to 6.0 |
| asymmetry, GJR, Student's t | 9.0 to 14.9 | 5.1 to 9.7 | 4.1 to 9.2 | 6.2 to 8.4 | 3.4 to 5.4 | 4.1 to 5.8 |
| asymmetry, EGARCH, Student's t | 8.1 to 10.3 | 5.3 to 7.3 | 3.7 to 6.5 | 4.7 to 6.8 | 2.5 to 6.6 | 1.4 to 6.0 |
| a rule from the middle on, in the variance | 17.7 to 21.0 | 11.4 to 12.2 | 8.4 to 10.2 | 5.9 to 6.8 | 3.1 to 4.1 | 5.5 to 6.9 |
| the volatility in the mean | 7.2 to 9.5 | 3.4 to 6.5 | 4.3 to 5.6 | 1.7 to 2.6 | 3.0 to 5.7 | 4.6 to 5.6 |
| a rule from the middle on, in the mean | 2.9 to 5.3 | 3.9 to 4.7 | 4.8 to 5.3 | 3.7 to 5.9 | 4.9 to 6.0 | 4.0 to 7.1 |

These shares come from a quick method that compares all series of a case with one critical value (see "Simulation"). `aw_garch()` simulates it for each series, from the estimates and residuals of the series itself. For the asymmetry in series of 500 values, where the table shows the most, we ran this complete analysis for 1,000 series with 199 simulated ones each ([script](../../research/garch/level.R), [log](../../research/garch/level.log)):

| Likelihood | Shocks | usual test | `aw_garch()` | `aw_garch()`, 10% level |
|---|---|---|---|---|
| normal | normal | 6.7 | 4.3 | 9.2 |
| normal | Student's t, 5 degrees of freedom | 10.2 | 6.9 | 11.4 |
| normal | chi-squared, 4 degrees of freedom | 17.0 | 7.1 | 13.0 |
| Student's t | normal | 8.2 | 6.2 | 10.3 |
| Student's t | Student's t, 5 degrees of freedom | 5.5 | 4.8 | 9.0 |
| Student's t | chi-squared, 4 degrees of freedom | 15.9 | 7.2 | 12.9 |

**The highest peak is not always an estimate.** In EGARCH models and in models with the volatility in the mean, a small change of one variance can grow in the later ones without end. There the likelihood jumps up and down with the smallest change of a parameter (Wintenberger, 2013), and its highest point says nothing about the series. We maximised the textbook likelihood of EGARCH(1,1) from 40 starting points ([script](../../research/garch/false-peaks.R), [log](../../research/garch/false-peaks.log)):

| Shocks | Model of the series | Values | Highest peak is no estimate | Its log-likelihood above that of the real peak | gamma there |
|---|---|---|---|---|---|
| normal | EGARCH | 500 | 22% | 3.0 | −0.10 |
| Student's t, 5 degrees of freedom | GARCH | 500 | 61% | 13.1 | −0.12 |
| Student's t, 5 degrees of freedom | EGARCH | 500 | 68% | 9.0 | −0.12 |
| chi-squared, 4 degrees of freedom | GARCH | 500 | 55% | 10.0 | −0.11 |
| chi-squared, 4 degrees of freedom | EGARCH | 500 | 68% | 12.3 | −0.11 |
| Student's t, 5 degrees of freedom | EGARCH | 1,000 | 9% | 7.0 | −0.10 |
| chi-squared, 4 degrees of freedom | EGARCH | 1,000 | 17% | 8.7 | −0.10 |

## Decision

1. **The likelihood of the published benchmark.** Programs differ in what stands for the time before the series. `aw_garch()` takes shocks and variances of average size, as Fiorentini, Calzolari and Panattoni (1996) do, and gives their estimates, their standard errors and the published robust ones to all six digits ([log](../../research/garch/benchmark.log)). `presample = FALSE` gives the likelihood of rugarch.
2. **The maximum.** The first derivatives are exact. They come from a second pass, from the last period to the first, that collects what a change of each variance and each residual does to the whole likelihood (the adjoint method), so the gradient costs about as much as the value, whatever the number of parameters. The second derivatives are differences of the first. The search compares up to 96 starting points and follows the best four. For four stock indices, three models and two distributions, its likelihood is that of tsgarch and rugarch or higher, up to 1e-6.
3. **Only real peaks.** The search keeps to parameters for which the influence of a variance on a later one never grows more than tenfold; at the estimates of real peaks we saw at most 5.7. A search that ends at the border of this region has found no peak, and its result counts only when no other search finds one. Then the verdict says that the likelihood has no clear peak and recommends another model. The sum of the gammas of EGARCH is not negative: a large shock does not calm the series.
4. **The share of falls is measured.** In a GJR model the persistence, how slowly a shock fades, counts gamma only for falls. Textbooks and programs count half of it, which is right for symmetric shocks. In shocks from a chi-squared distribution with 4 degrees of freedom, falls have 32% of the squares; in the returns of the four indices they have 52% to 55%. With one half, the usual limit `alpha + gamma / 2 + beta < 1` cuts off models that are valid. In our first version, 17% of the estimates for skewed shocks were at this limit, and the confidence limits missed the true persistence in 17% to 18% of the series. Now the share comes from the shocks that the mean with its ARMA terms leaves, before the search, and counts in the persistence, its limit and the forecasts.
5. **The distribution of the t values comes from simulated series.** For each effect, `B` series are made from the model without this effect and the standardised residuals of the series itself, drawn with replacement, and each is estimated completely in the same way, with robust standard errors (Bollerslev and Wooldridge, 1992). The p-value is the share of series with a larger absolute t value. The confidence limits come from series of the estimated model. For an effect, the critical value moves from this one at the estimate to that of the first simulation at zero, so that the limits exclude zero exactly when p < 0.05.

   The simulated series must be searched as closely as the series itself. A search that stops a little before an edge, at an alpha of 0.0004 instead of zero, gives a standard error of another kind. In our first version, which stopped early to save time, this made the test of asymmetry find one in 8% to 10% of the series of 500 values without any.

   We compared five ways to set limits for the persistence: the normal distribution, absolute t values, separate t values for each side, the differences and the percentiles. Absolute t values missed the true value least often.
6. **Edges.** An alpha or beta can be zero, the persistence one, Student's t normal. An estimate there has no standard error, and the bootstrap is not exact (Andrews, 2000). The limits then come from the differences between the estimates of the simulated series and the value that made them, and the output shows no p-value. When the variance does not react to shocks at all, there is no persistence and no asymmetry to report. The simulated series start their search inside the parameter space, because a search that starts at an edge does not leave it.
7. **Tests of the residuals that count the estimation.** The estimated parameters take part of the autocorrelation out of the residuals and their squares. The tests use the covariance matrix that the autocorrelations then have (Li and Mak, 1994), here for any distribution of the shocks. After ARMA terms, some combinations of autocorrelations are almost zero whatever the series; they are left out, and there are as many more lags as there are ARMA terms. A test of random order, which is exact, asks before all this whether the volatility clusters.
8. **The conclusion is repeated with other choices,** as in [ADR-0021](0021-interrupted-time-series.md): the other distribution, one more and one less term, another mean, the other form of the effect, as far as these models fit about as well (an AIC at most 4 above the best), and without the three largest shocks. The two halves of the series are compared as well. The verdict says for each effect whether it is the same everywhere, whether only the evidence is weaker, or whether the conclusion depends on the choice. A persistence that is lower in both halves is reported as a sign that the long-run variance changed in between (Lamoureux and Lastrapes, 1990).
9. **Student's t is not trusted with skewed shocks.** It is symmetric, and with skewed shocks its estimates move away from the truth (Newey and Steigerwald, 1997): for shocks from a chi-squared distribution with 4 degrees of freedom and 2,000 values we saw an asymmetry of 0.155 instead of 0.100 (medians), while the normal distribution gave 0.104 ([script](../../research/garch/skewed.R), [log](../../research/garch/skewed.log)). Its likelihood is higher all the same, so an AIC would recommend it. `aw_garch()` compares the centre that Student's t finds with the mean of the shocks. When they lie more than 7% of a standard deviation apart, the verdict recommends the normal distribution, which then counts as a check, and an analysis with the normal distribution does not take Student's t as one. The four indices are not affected.
10. **Is the forecast any good?** `aw_garch_check()` replays the second part of the series and compares the forecasts with a constant variance and with a moving average, by a loss that ranks forecasts rightly although nobody sees the volatility (Patton, 2011) and the test of [ADR-0020](0020-arima.md). Each forecast uses only what was known before it, the starting values of the search included. The function also counts how often the values fall below the 1% and 5% limits (value at risk).
11. **Speed makes this possible.** One call with the checks estimates about 4,000 simulated series completely.

## Simulation

1,000 series per number, 500 to 2,000 values, GARCH(1,1) with shocks that are normal, Student's t with 5 degrees of freedom, or skewed (chi-squared with 4 degrees of freedom); the simulation error of 5% is 0.7 points. The critical values come from all series of a case together, one simulated series for each (Giacomini, Politis and White, 2013); 1,000 series with 999 simulated ones each would take days.

Series with an effect: how often the 95% limits miss its true value, and how often our test finds it.

| Effect: its limits miss the truth | usual limits, 500 values | 1,000 | 2,000 | `aw_garch()`, 500 values | 1,000 | 2,000 |
|---|---|---|---|---|---|---|
| asymmetry, GJR, normal likelihood | 5.0 to 14.0 | 5.3 to 10.5 | 5.5 to 6.9 | 3.9 to 10.3 | 4.1 to 5.0 | 3.1 to 6.3 |
| asymmetry, GJR, Student's t | 5.2 to 10.7 | 5.1 to 8.6 | 4.9 to 9.9 | 3.8 to 6.7 | 1.8 to 6.9 | 0.7 to 5.2 |
| asymmetry, EGARCH, Student's t | 6.7 to 10.7 | 5.2 to 10.8 | 5.8 to 14.1 | 4.0 to 5.1 | 4.2 to 4.9 | 4.6 to 5.9 |
| a rule from the middle on, in the variance | 18.9 to 21.6 | 11.8 to 13.8 | 8.5 to 10.1 | 4.8 to 7.0 | 4.4 to 4.9 | 4.0 to 5.3 |
| the volatility in the mean | 7.1 to 8.8 | 4.5 to 6.2 | 3.9 to 4.6 | 1.7 to 2.4 | 3.5 to 6.0 | 4.1 to 4.9 |
| a rule from the middle on, in the mean | 4.1 to 5.3 | 4.3 to 5.2 | 4.2 to 6.4 | 4.0 to 5.5 | 4.6 to 5.3 | 4.6 to 8.1 |

| Effect: found by `aw_garch()` | 500 values | 1,000 | 2,000 |
|---|---|---|---|
| asymmetry, GJR, normal likelihood | 15.7 to 61.6 | 10.3 to 93.3 | 8.3 to 99.9 |
| asymmetry, GJR, Student's t | 13.3 to 63.0 | 11.5 to 92.3 | 12.7 to 99.9 |
| asymmetry, EGARCH, Student's t | 48.7 to 72.7 | 78.6 to 97.9 | 97.0 to 100.0 |
| a rule from the middle on, in the variance | 11.0 to 13.0 | 17.8 to 22.4 | 29.6 to 50.3 |
| the volatility in the mean | 2.3 to 3.0 | 10.3 to 13.7 | 16.6 to 23.3 |
| a rule from the middle on, in the mean | 23.7 to 25.5 | 44.1 to 47.9 | 72.1 to 79.7 |

The persistence in the same series: how often the 95% limits miss it.

| Model | usual limits, 500 values | 1,000 | 2,000 | `aw_garch()`, 500 values | 1,000 | 2,000 |
|---|---|---|---|---|---|---|
| asymmetry, GJR, normal likelihood | 5.4 to 26.0 | 5.0 to 14.3 | 4.6 to 11.2 | 1.5 to 4.3 | 2.9 to 8.8 | 4.1 to 5.7 |
| asymmetry, GJR, Student's t | 5.1 to 28.1 | 4.8 to 19.3 | 3.8 to 16.5 | 1.0 to 3.5 | 5.6 to 17.1 | 4.1 to 14.3 |
| asymmetry, EGARCH, Student's t | 8.2 to 11.3 | 5.1 to 6.4 | 4.2 to 5.4 | 3.7 to 4.5 | 3.5 to 5.2 | 3.3 to 5.4 |
| a rule from the middle on, in the variance | 4.9 to 10.0 | 3.2 to 6.2 | 3.1 to 5.9 | 0.0 to 0.3 | 3.1 to 4.7 | 3.5 to 6.5 |
| the volatility in the mean | 3.5 to 11.7 | 3.3 to 6.9 | 3.4 to 5.6 | 0.0 to 1.2 | 3.7 to 4.0 | 4.0 to 5.8 |
| a rule from the middle on, in the mean | 3.9 to 10.3 | 3.5 to 6.9 | 2.7 to 5.6 | 0.5 to 1.5 | 3.8 to 4.2 | 4.5 to 6.3 |

Where `aw_garch()` finds little, there is little to find. In 500 values, a rule that raises the long-run variance by 65% is found in only 11% to 13% of the series, in 2,000 values in 30% to 50%: a short series in which nothing is found does not show that the rule did nothing. The asymmetry of skewed shocks is found in 8% to 16% whatever the length, because their falls are never large. The limits of the persistence are too narrow in one case, Student's t with skewed shocks (17% and 14%), for the reason in decision 9; the verdict warns of it. In up to 5% of the series of 500 values the estimated variance does not react to shocks at all, so there is no persistence to report.

The tests of the residuals, 500 series per number ([script](../../research/garch/residuals.R), [log](../../research/garch/residuals.log)): how often they reject at the 5% level a model that is right.

| Model | values | autocorrelation, `aw_garch()` | Ljung-Box | clusters of volatility, `aw_garch()` | Ljung-Box |
|---|---|---|---|---|---|
| GARCH, normal shocks | 500 | 5.6 | 6.0 | 5.4 | 3.4 |
| GARCH, normal shocks | 2,000 | 6.0 | 6.0 | 3.2 | 1.6 |
| GARCH, normal likelihood, t shocks | 500 | 3.6 | 4.0 | 3.8 | 3.0 |
| GARCH, normal likelihood, t shocks | 2,000 | 6.2 | 6.2 | 4.6 | 4.0 |
| GARCH, normal likelihood, skewed shocks | 500 | 3.6 | 3.8 | 4.0 | 3.6 |
| GARCH, normal likelihood, skewed shocks | 2,000 | 4.6 | 4.6 | 5.2 | 4.4 |
| GJR with an AR(1) mean, t | 500 | 5.6 | 7.0 | 4.2 | 4.2 |
| GJR with an AR(1) mean, t | 2,000 | 6.0 | 6.2 | 4.6 | 3.6 |
| GJR with AR(1) and risk in the mean, t | 500 | 4.4 | 5.0 | 5.2 | 5.0 |
| GJR with AR(1) and risk in the mean, t | 2,000 | 5.2 | 6.8 | 5.2 | 5.0 |
| EGARCH, t | 500 | 3.6 | 3.8 | 6.0 | 5.6 |
| EGARCH, t | 2,000 | 4.2 | 4.2 | 6.8 | 6.0 |
| GARCH with an ARMA(2,1) mean | 500 | 2.4 | 3.6 | 5.0 | 3.0 |
| GARCH with an ARMA(2,1) mean | 2,000 | 3.4 | 5.2 | 5.0 | 2.6 |

They notice models that are wrong: an autocorrelation of 0.1 that the model leaves out in 30% of the series with 500 values and in 89% with 2,000, and a variance that follows the shock of two days ago instead of the last one in 83% and 100%.

## Equivalence

- The published benchmark, coefficients and standard errors, to all published digits.
- The likelihood is that of the model written out in R within 1e-9, for 72 models with ARMA terms, regressors, the volatility in the mean and both distributions; the gradient is that of the same code by differences.
- `tsgarch` 1.0.5: the same maximum in 24 models of 4 series, coefficients within 2e-4, robust standard errors within 9e-6 (relative). For EGARCH the standard errors differ by 2% to 8%: its likelihood has a kink wherever a residual is zero, which counts in our second derivatives. `rugarch` 1.5.6: the same maximum, and with one half as the share of falls the same forecasts.
- The estimates of a model without an effect, which make the simulated series, are those of the smaller model.
- Estimates, p-values and limits do not change with the unit of the series.

## Clean-room record

Sources: the papers cited here, the help pages of rugarch, tsgarch, fGarch and tseries, the vignette of tsgarch, and what these packages return. The border in decision 3, the share of falls in decision 4, the critical value between two simulations in decision 5 and the choice of lags and directions in decision 7 are our own.

## Consequences

- A study of volatility gets a test that holds what it says, and the reader sees which choices the conclusion depends on.
- The limits are for the effects and the persistence of one model. Forecasts take the parameters as known.
- One series cannot rule out that something else changed at the same time as the regressor in the variance. The guide says so and recommends a second market without the change.

## References

- Andrews, D. W. K. (2000). Inconsistency of the bootstrap when a parameter is on the boundary of the parameter space. *Econometrica*, 68(2), 399-405.
- Bollerslev, T. (1986). Generalized autoregressive conditional heteroskedasticity. *Journal of Econometrics*, 31(3), 307-327.
- Bollerslev, T., & Wooldridge, J. M. (1992). Quasi-maximum likelihood estimation and inference in dynamic models with time-varying covariances. *Econometric Reviews*, 11(2), 143-172.
- Charles, A., & Darné, O. (2019). The accuracy of asymmetric GARCH model estimation. *International Economics*, 157, 179-202.
- Engle, R. F., Lilien, D. M., & Robins, R. P. (1987). Estimating time varying risk premia in the term structure: The ARCH-M model. *Econometrica*, 55(2), 391-407.
- Fiorentini, G., Calzolari, G., & Panattoni, L. (1996). Analytic derivatives and the computation of GARCH estimates. *Journal of Applied Econometrics*, 11(4), 399-417.
- Giacomini, R., Politis, D. N., & White, H. (2013). A warp-speed method for conducting Monte Carlo experiments involving bootstrap estimators. *Econometric Theory*, 29(3), 567-589.
- Glosten, L. R., Jagannathan, R., & Runkle, D. E. (1993). On the relation between the expected value and the volatility of the nominal excess return on stocks. *Journal of Finance*, 48(5), 1779-1801.
- Hill, C., & McCullough, B. D. (2019). On the accuracy of GARCH estimation in R packages. *Econometric Research in Finance*, 4(2), 133-156.
- Lamoureux, C. G., & Lastrapes, W. D. (1990). Persistence in variance, structural change, and the GARCH model. *Journal of Business & Economic Statistics*, 8(2), 225-234.
- Li, W. K., & Mak, T. K. (1994). On the squared residual autocorrelations in non-linear time series with conditional heteroskedasticity. *Journal of Time Series Analysis*, 15(6), 627-636.
- McCullough, B. D., & Renfro, C. G. (1999). Benchmarks and software standards: A case study of GARCH procedures. *Journal of Economic and Social Measurement*, 25(2), 59-71.
- Nelson, D. B. (1991). Conditional heteroskedasticity in asset returns: A new approach. *Econometrica*, 59(2), 347-370.
- Newey, W. K., & Steigerwald, D. G. (1997). Asymptotic bias for quasi-maximum-likelihood estimators in conditional heteroskedasticity models. *Econometrica*, 65(3), 587-599.
- Patton, A. J. (2011). Volatility forecast comparison using imperfect volatility proxies. *Journal of Econometrics*, 160(1), 246-256.
- Wintenberger, O. (2013). Continuous invertibility and stable QML estimation of the EGARCH(1,1) model. *Scandinavian Journal of Statistics*, 40(4), 846-867.

# ADR-0021: Interrupted time series with tests that are right in short series

**Status:** Accepted, 23 December 2026 · **Function:** `aw_its()` in [`r/R/its.R`](../../r/R/its.R) · **Tests:** [`test-its.R`](../../r/tests/testthat/test-its.R) · **Data:** [`research/arima/`](../../research/arima/README.md)

## Context

Did a law, a price or a treatment change the course of a series? In health research and in management the answer comes from segmented regression of an interrupted time series (Wagner et al., 2002; Lopez Bernal, Cummins and Gasparrini, 2017): a line before the change, another level and slope after it. Such series are short, often 24 to 60 values, and neighbouring values are alike. The usual tests then find changes that do not exist. In the simulations of Turner et al. (2021) every method underestimated the autocorrelation, restricted maximum likelihood least, and the confidence intervals were generally too narrow; the authors ask for better methods, above all for short series. In those of Kim and Lee (2026), the ARIMA model found a change of level that was not there in 13.8% of the series and a change of slope in 37.2%, instead of 5%.

We repeated this with the methods that R users apply ([script](../../research/arima/its-level.R), [log](../../research/arima/its-level.log)). The table has the share of 1,000 series **without any change** for which a method reports an average effect at the 5% level.

| Values | Autocorrelation | Least squares | Newey-West, one lag | Newey-West, automatic lag | `arima()` | REML with t test | `aw_its()` |
|---|---|---|---|---|---|---|---|
| 24 | 0 | 6.2% | 14.1% | 32.3% | 17.8% | 8.3% | **6.0%** |
| 24 | 0.4 | 16.9% | 23.0% | 34.6% | 20.3% | 8.6% | **4.9%** |
| 24 | 0.8 | 43.8% | 43.5% | 46.9% | 34.6% | 14.0% | **7.8%** |
| 48 | 0 | 5.6% | 10.0% | 25.4% | 10.3% | 6.3% | **4.8%** |
| 48 | 0.4 | 17.6% | 17.6% | 24.8% | 12.4% | 7.4% | **5.2%** |
| 48 | 0.8 | 48.3% | 44.3% | 41.5% | 22.7% | 10.4% | **6.4%** |
| 100 | 0 | 4.7% | 6.7% | 17.3% | 7.2% | 5.4% | **4.5%** |
| 100 | 0.4 | 21.3% | 16.8% | 19.4% | 8.8% | 5.4% | **4.4%** |
| 100 | 0.8 | 52.6% | 45.3% | 34.5% | 14.4% | 7.2% | **4.7%** |

The test for any change, of level or slope, is worse: up to 72% for least squares, 64% for Newey-West and 45% for `arima()`.

## Decision

1. **Model.** A line before the change, a new level and slope from it on, harmonic terms for the season, further regressors in `xreg`, and autoregressive errors of order one unless the user asks for others. Restricted maximum likelihood estimates the autocorrelation, with less bias than ordinary maximum likelihood.
2. **The distribution of the t statistics comes from simulated series.** `B` series from the estimated error model, without a change, are estimated in the same way, and their t values give the p-values and the confidence limits (a parametric bootstrap of the t statistic). McKnight, McKean and Huitema (2000) proposed the idea with least-squares methods and a second bootstrap for the bias. We tried a correction of the bias as well; with restricted maximum likelihood it changed nothing worth its time.
3. **The effect in one number** is the average difference between the series and the earlier line over all periods after the change. The change of level at the start, the change of slope and the effect at the last value are reported beside it, and one test covers level and slope together.
4. **Three conclusions are possible,** and `verdict` states one: the series changed, with the average effect; the series changed, but its average effect is uncertain, because a short earlier course is drawn over a long time; or no effect is shown, with the size of effect that the analysis would often miss. The average effect is tested first. If the second test, of level and slope together, counted at the same 5%, one of the two would find a change in 7% to 8% of the series without one. So it counts only below 1%.
5. **The conclusion is repeated with other choices:** the other models of the errors that fit about as well (independent, AR(1), AR(2), MA(1), ARMA(1,1), and a seasonal AR(1) for series with a season; an AICc at most 4 above the best), and the series without each single value. The verdict has three levels: the conclusion is the same; the estimate stays within the confidence interval, but a p-value crosses the limit, so the evidence is not strong; or the conclusion depends on the choice.
6. **Does the series itself place the change at this date?** The likelihood with the change at each time up to a quarter of the series before and after the date gives a 95% confidence set of dates (Hansen, 2000). When the date is not in it, something else may be the cause, and the verdict says so. An example is the flow of the Nile, which changed near 1898 (Cobb, 1978): with the wrong date 1905 the test reports a change (p = 0.016), but the set has the years 1897 to 1900.

   Our first version asked for p < 0.05 with every choice, also with error models that do not fit and with the change dated one or two periods earlier or later. The simulation showed that this was worse than no check. A real and abrupt change gets weaker with a wrong date, so real effects failed more often than false ones: with an autocorrelation of 0.8, one period later, 93% against 57%. Only 3% to 15% of the real effects passed all checks.
7. **The yardstick is tested.** The comparison draws the earlier line further. Whether the earlier course was a line at all is tested by the largest F statistic of a change of level and slope at up to 12 earlier dates (Andrews, 1993), against simulated series. Our first version estimated the errors once, under the line. Then a bend passes for autocorrelation, and the larger it is, the less the test sees: with 100 values and independent errors it found a bend of 4 standard deviations always and one of 8 in 18% of the series. Now the errors are estimated at each date with the change allowed, and the simulated series use the errors of the best date, corrected for the bias of that estimate. A Ljung-Box test looks for autocorrelation in the residuals.
8. **Speed makes this possible.** With the checks, a call estimates up to 7,000 simulated series completely and tests about 700 more at 12 dates each. For 48 values this takes 1.0 s on our laptop, for 192 monthly values with a season 9 s, because an autoregression needs only the products of the lags ([ADR-0020](0020-arima.md), decision 3).

## Simulation

1,000 series per number unless stated otherwise, 199 simulated series in each analysis. The simulation error of 5% is 0.7 points.

- `aw_its()` with a supposed change in the middle, 24, 48 and 100 values, autocorrelation 0, 0.4 and 0.8: level 3.6 to 5.8%, average effect 4.4 to 7.8%, any change 4.6 to 8.6%. The highest values belong to 24 values with an autocorrelation of 0.8.
- A change after a quarter or three quarters of 48 values: average effect 3.8 to 6.9%.
- When the errors are not first-order autoregressive, as the analysis assumes (48 values):

| Errors | Level | Average effect | Any change |
|---|---|---|---|
| AR(2), 0.5 and 0.3 | 11.2% | 18.0% | 22.6% |
| MA(1), 0.6 | 2.1% | 1.9% | 1.3% |
| ARMA(1,1), 0.8 and -0.4 | 11.3% | 14.9% | 18.7% |
| random walk | 4.1% | 11.6% | 11.2% |
| AR(1), t with 3 df | 6.1% | 3.8% | 5.3% |
| AR(1), exponential | 5.6% | 3.6% | 5.2% |
| AR(1), variance doubles | 5.7% | 2.4% | 7.2% |

- An average effect of the size `detectable` was found in 61 to 79% of the series. The size comes from the simulated series; it does not count that the autocorrelation itself is estimated, which matters most in short, strongly autocorrelated series.
- The test of the earlier course, with 600 series for a line and 300 for each bend:

| Values | Autocorrelation | A line: "not a line" | Bend of 4 | Bend of 8 |
|---|---|---|---|---|
| 24 | 0 | 6.0% | 87% | 98% |
| 24 | 0.4 | 7.5% | 53% | 82% |
| 24 | 0.8 | 14.3% | 31% | 50% |
| 48 | 0 | 6.3% | 100% | 100% |
| 48 | 0.4 | 5.7% | 86% | 100% |
| 48 | 0.8 | 5.5% | 31% | 55% |
| 100 | 0 | 4.5% | 100% | 100% |
| 100 | 0.4 | 5.0% | 100% | 100% |
| 100 | 0.8 | 5.0% | 38% | 83% |

The weak spot is an error process that remembers longer than the model allows, such as the AR(2) in the table. This is why the checks repeat the analysis with other error models. A second simulation shows what they add ([script](../../research/arima/its-checks.R), [log](../../research/arima/its-checks.log)): 400 series of 48 values per line, without a change and with one of the size `detectable`.

| Errors | No change: "changed" | and the same with all choices | Change: "changed" | and the same with all choices |
|---|---|---|---|---|
| independent | 6% | 2% | 76% | 48% |
| AR(1), 0.4 | 4% | 1% | 77% | 49% |
| AR(1), 0.8 | 8% | 3% | 84% | 48% |
| AR(2), 0.5 and 0.3 | 22% | 4% | 81% | 32% |
| ARMA(1,1), 0.8 and -0.4 | 19% | 3% | 73% | 31% |
| random walk | 10% | 6% | 88% | 47% |

All numbers are shares of all series. With a wrong error model, the test alone reports a change that is not there in up to 22% of the series. A report that also holds with every other choice comes in 3% to 6% of them, and in 1% to 3% when the model is right. Of the real changes, 31% to 49% pass everything. The others keep the word "changed", with the note that the evidence is not strong.

The question about the date does its work too. When a change of twice this size came three values before or after the supposed date, the test alone still reported a change in up to 51% of the series; in 97% to 100% of these the verdict adds that the series itself places the change at another time. When the date was right, it said so wrongly in 0% to 2%.

## Equivalence

- Estimates and standard errors are those of `nlme::gls()` with `corAR1()`, and with missing values those of `corCAR1()`.
- The simulated series have the correlation matrix of `ARMAacf()` within 1e-10 for autoregressive, moving-average, mixed and seasonal errors.
- With independent errors the estimates are those of `lm()`. Leaving out a value equals declaring it missing.
- P-values do not change when the series is multiplied, or when a line is added to it.

## Clean-room record

Sources: the papers cited here, the help pages of nlme and sandwich, and what these packages return. The form of the test in decision 7 is our own.

## Consequences

- Evaluations of a policy with few values get a test that holds what it says, and the reader sees which choices the conclusion depends on.
- One series cannot rule out that something else happened at the same time. The output and the guide say so and recommend a series that the change did not touch, as a regressor. For several units, some with the change and some without, there are the panel models ([ADR-0017](0017-panel-models.md), [ADR-0018](0018-few-units.md)).

## References

- Andrews, D. W. K. (1993). Tests for parameter instability and structural change with unknown change point. *Econometrica*, 61(4), 821-856.
- Cobb, G. W. (1978). The problem of the Nile: Conditional solution to a changepoint problem. *Biometrika*, 65(2), 243-251.
- Hansen, B. E. (2000). Sample splitting and threshold estimation. *Econometrica*, 68(3), 575-603.
- Kim, S., & Lee, J. (2026). Comparative evaluation of interrupted time series analytical methods for healthcare quality improvement research: A Monte Carlo simulation study. *BMC Medical Research Methodology*, 26, 238.
- Lopez Bernal, J., Cummins, S., & Gasparrini, A. (2017). Interrupted time series regression for the evaluation of public health interventions: A tutorial. *International Journal of Epidemiology*, 46(1), 348-355.
- McKnight, S. D., McKean, J. W., & Huitema, B. E. (2000). A double bootstrap method to analyze linear models with autoregressive error terms. *Psychological Methods*, 5(1), 87-101.
- Turner, S. L., Forbes, A. B., Karahalios, A., Taljaard, M., & McKenzie, J. E. (2021). Evaluation of statistical methods used in the analysis of interrupted time series studies: A simulation study. *BMC Medical Research Methodology*, 21, 181.
- Wagner, A. K., Soumerai, S. B., Zhang, F., & Ross-Degnan, D. (2002). Segmented regression analysis of interrupted time series studies in medication use research. *Journal of Clinical Pharmacy and Therapeutics*, 27(4), 299-309.

<h1 class="visually-hidden">Arwad: R, compiled</h1>

<img class="arwad-banner arwad-banner-light" src="arwad-banner-light.png" alt="Arwad: R, compiled. Open-source statistics for researchers.">
<img class="arwad-banner arwad-banner-dark" src="arwad-banner-dark.png" alt="Arwad: R, compiled. Open-source statistics for researchers.">

<p class="arwad-lead"><strong>Statistics for your study, in R.</strong> Install Arwad with one line, follow a step-by-step guide, and check whether your conclusion holds. The heavy computing runs as native code, and the results are checked against the R packages that researchers already use, wherever there is one.</p>

```r
install.packages("arwad", repos = c("https://arwad.dev", getOption("repos")))
```

<p class="arwad-actions"><a class="arwad-primary" href="articles/get-started.html">Get started</a><a href="articles/pls-sem.html">PLS-SEM, step by step</a><a href="articles/panel.html">Panel data</a><a href="articles/time-series.html">Time series</a><a href="articles/meta-analysis.html">Meta-analysis</a><a href="articles/dea.html">Efficiency analysis (DEA)</a><a href="articles/conclusion-checks.html">Does the conclusion hold?</a><a href="articles/progress.html">What is new</a></p>

- <span class="arwad-figure">19.3×</span> faster PLS-SEM bootstrap than `seminr` on the same four cores: 10,000 resamples of the ECSI model in 12.5 s instead of 241.4 s.
- <span class="arwad-figure">43.7×</span> faster regression bootstrap than the usual `lm()` loop.
- <span class="arwad-figure">8.1×</span> faster bootstrap of efficiency scores (DEA) than `Benchmarking`, one core each: 2,000 replicates for 100 units in 4.3 s instead of 34.9 s.
- <span class="arwad-figure">0.04 s</span> for 1,000 resamples of a panel with 100 units and random effects, against 40 s for a loop over `plm()`: Arwad works on sums over each unit instead of its rows.
- <span class="arwad-figure">Bit for bit</span> the estimates of GNU R and `seminr`, on Linux, macOS and Windows in every test run.
- <span class="arwad-figure">206</span> R functions in the equivalence corpus, every one compiled.

Preliminary figures from one laptop; the method and the raw data are in the [benchmark report](https://github.com/bashar-al-agha/arwad/blob/main/bench/phase2/REPORT.md).

## What is new

*December 2026 and January 2027, in the development version.*

- **Logistic regression: does the coefficient have an estimate at all?** If nobody in one group had the event, `glm()` reports a number that means nothing, often without a warning. `aw_glm_check()` finds it, proves it, and gives a limit and a p-value that hold in small groups. [Step-by-step guide](articles/logistic-regression.html)
- **What Arwad calculates is written down first.** Each method gets a specification with laws that hold for every data set, and a program in another language checks them on random data after every change. [How it works](articles/specification.html)
- **Meta-analysis: what do the studies say together?** `aw_meta()` gives the mean effect, the effect to expect in the next study and the reasons why studies differ, with limits that hold with few studies and a verdict in words. [Step-by-step guide](articles/meta-analysis.html)
- **Volatility: did the rule calm the market?** Prices have calm and restless times. `aw_garch()` says whether a rule changed the volatility, whether falls shake a market more than rises, and how large the risk of tomorrow is, with a verdict in words. [Step-by-step guide](articles/volatility.html)
- **Time series: did the change work?** A new law, a price, a treatment: `aw_its()` says whether the numbers changed because of it, with tests that hold in short series and a verdict in words. `aw_arima_select()` finds the best forecasting model, and `aw_forecast_check()` says whether its forecasts are any good. [Step-by-step guide](articles/time-series.html)
- **Panel data: fixed or random effects.** The same firms, hospitals or countries over several years, with clustered standard errors, the tests that studies report, a fast bootstrap, and p-values that hold with only 10 or 20 units. [Step-by-step guide](articles/panel.html)
- **Efficiency analysis (DEA) with confidence intervals.** Which hospitals, banks or schools get the most out of what they use, and how sure can we be? [Step-by-step guide](articles/dea.html)
- **Does the conclusion hold?** One call estimates every model a reviewer might ask for and says whether a panel result stands ([guide](articles/panel.html#does-the-conclusion-hold)). Four checks do the same for surveys with wrong answers or weak scales ([guide](articles/conclusion-checks.html))
- **The rest of a PLS-SEM study.** Group comparison, hidden groups, endogeneity, importance and necessity: ten more analyses since release 0.2.0.

- **One line to install.** The package comes compiled with all its analyses; on Windows and macOS it needs no other tool. [Get started](articles/get-started.html)

[Everything new, in preparation and planned](articles/progress.html)

## For PLS-SEM researchers

**The same object, the same numbers, sooner.** Estimate the model with `seminr` as usual. One line swaps its bootstrap for Arwad's compiled engine, which draws the same resamples and returns `seminr`'s own result object, so `summary()`, plots and confidence intervals work unchanged.

```r
library(seminr)
library(arwad)
model <- estimate_pls(mobi, measurement, structure)
# was: bootstrap_model(model, nboot = 10000, seed = 123)
boot <- aw_boot_pls(model, nboot = 10000, seed = 123, cores = 4)
summary(boot)$bootstrapped_paths
```

`measurement` and `structure` are the usual `constructs()` and `relationships()`. Path coefficients, loadings, weights and total effects are identical to `bootstrap_model()`'s; models the engine does not cover yet are passed to `seminr` itself. The [step-by-step guide](articles/pls-sem.html) goes from the model to BC and BCa intervals, indirect effects, moderation, CVPAT, PLSpredict and the report.

## For efficiency studies

**Scores you can defend.** Data envelopment analysis (DEA) scores every unit against the best practice in your data. `aw_dea()` proves each score from the data before it returns it, and `aw_boot_dea()` corrects the scores for bias and adds confidence intervals.

```r
X <- hospitals[, c("beds", "staff")]
Y <- hospitals[, c("inpatients", "outpatients")]
aw_dea(X, Y, RTS = "vrs", ORIENTATION = "in")
aw_boot_dea(X, Y, NREP = 2000)
```

The names and results are those of the `Benchmarking` package, so its tools work on them. The [guide](articles/dea.html) goes from the table to targets, scale efficiency, intervals and the text for the paper.

## For panel data

**One table, the usual questions.** Fixed or random effects? Which standard errors? `aw_panel()` estimates the models with the argument names of `plm`, `aw_panel_tests()` runs the tests that studies report, and `aw_boot_panel()` resamples whole units.

```r
fe <- aw_panel(waiting ~ nurses + patients + factor(year), hospitals,
               index = c("hospital", "year"))
summary(fe, vcov = aw_panel_vcov(fe))  # clustered by hospital
aw_panel_tests(fe)                     # F, Breusch-Pagan, Hausman
aw_boot_panel(fe, B = 2000)
aw_panel_wild(fe)                      # only 10 or 20 hospitals
aw_panel_robustness(fe, "nurses",      # does the conclusion hold?
                    optional = c("patients", "factor(year)"))
```

Trying several models and reporting the best one is how false findings are made: in simulated studies without any effect, the best of 32 models looked significant in 24% to 28% of the cases, not in 5%. `aw_panel_robustness()` corrects for the choice (5% to 6%) and shows all models in one figure. The [guide](articles/panel.html) goes from the table to the model, the tests, the check and the text for the paper.

## For time series

**Did the new law work, and what comes next?** `aw_its()` compares a series with the course it had before a change, repeats the analysis with every choice a reviewer might question, and answers in words. `aw_arima_select()` compares all ARIMA models up to a size and forecasts with the best one.

```r
belts <- aw_its(Seatbelts[, "drivers"], start = c(1983, 2), log = TRUE)
belts                     # the effect, and whether it holds
plot(belts)               # the course with and without the law

model <- aw_arima_select(log(AirPassengers))
predict(model, 12)
aw_forecast_check(model)  # better than "the same as last year"?
```

Neighbouring months are alike, and the usual regression takes that for proof: in simulated series of 48 values without any change it reported an effect in up to 48% of the cases, not in 5%. `aw_its()` stayed between 5% and 6% when its model of the autocorrelation was right, and its checks test that too. The [guide](articles/time-series.html) goes from the numbers to the effect, the checks, a forecast and the text for the paper.

## For prices and risk

**Did the rule calm the market, and how large is tomorrow's risk?** `aw_garch()` estimates how shocks spread over the next days, tests what changes the volatility, and repeats the analysis with every choice a reviewer might question.

```r
returns <- 100 * diff(log(price))
fit <- aw_garch(returns, dist = "t", vreg = cbind(rule = rule))
fit                   # did the rule change the volatility, and does this hold?
predict(fit, 5)       # the next five days: expected change, volatility, limits
aw_garch_check(fit)   # is the forecast of the risk any good?
```

The usual test of such a model needs very long series: with 500 values it reported a rule that does nothing in 18% to 21% of the simulated cases, not in 5%; `aw_garch()` did so in 6% to 7%. The [guide](articles/volatility.html) goes from the prices to the effect, the checks, the value at risk and the text for the paper.

## For reviews of many studies

**Sixteen studies, sixteen answers: what do they say together?** `aw_effect()` turns means, counts or correlations into effects, and `aw_meta()` combines them.

```r
effects <- aw_effect("ZCOR", r, n, data = studies)
fit <- aw_meta(effects, labels = study)
fit                              # the mean, a new study, and does it hold?
plot(fit)                        # forest plot; "funnel" for the funnel plot
aw_meta(effects, ~ adjusted)     # why do the studies differ?
aw_meta(effects, study = paper)  # several results from one study
```

Most meta-analyses have few studies, and then the usual limits are too narrow: in simulated ones of 3 to 20 studies without an effect, the most used method found one in up to 34% of the cases, not in 5%. `aw_meta()` did so in at most 6%. The [guide](articles/meta-analysis.html) goes from the numbers in the papers to the mean effect, the checks, the figures and the text for the paper.

## Does the conclusion hold?

**Four checks for survey studies (experimental).** Would your conclusion still stand if some answers were wrong, the scales less reliable than they look, or one question measured something else? `aw_ordinal_items()`, `aw_measurement_robustness()`, `aw_latent_robustness()` and `aw_path_robustness()` answer from the data you already have. The [guide](articles/conclusion-checks.html) says which one fits your worry, how to run it and how to report it.

## Why Arwad

**R's answers, bit for bit.** Compiled code draws from R's own random-number streams and calls R's own BLAS, LAPACK and QR. Every engine is checked against its reference package on Linux, macOS and Windows in every test run.

**Checked against the definition, not only against other software.** What a method calculates is written in a [specification](articles/specification.html) with laws that hold for every data set. Three methods have theirs, the others follow one by one.

**Native speed, no new language.** Loops run 11 to 33 times faster than R's byte code, and the bootstrap engines 7 to 15 times faster than the same algorithm in R. Nothing has to be rewritten in C or C++.

**All of CRAN, still there.** Arwad is an R package today: it compiles the functions you choose and leaves the rest to GNU R. Anything it cannot compile runs in R, with a message that says why.

## What Arwad covers

Each analysis is checked against its reference package; the design decision records (ADRs) state how.

| Analysis | Arwad | Checked against | Agreement |
|---|---|---|---|
| Compile your own functions | `aw_compile()` | GNU R | bit for bit on the 206-function corpus |
| Regression bootstrap (OLS; weighted *) | `aw_boot_ols()` | `stats::lm` | bit for bit on 55 designs; weighted on 50 |
| Generalised linear models: logistic, Poisson, Gaussian | `aw_glm_fit()`, `aw_boot_glm()` | `stats::glm` | identical on 165 fits, warnings included |
| Logistic and Poisson models without finite estimates: proof, limit, p-value * | `aw_glm_check()` | linear programming; complete counts of all outcomes | the same verdict on 3,994 random data sets; false findings in at most 3.7% of studies without a difference ([specification](https://github.com/bashar-al-agha/arwad/blob/main/spec/methods/glm/README.md)) |
| PLS-SEM bootstrap | `aw_boot_pls()` | `seminr` | bit for bit on 159 models (HTMT within four units in the last place) ([ADR-0006](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0006-pls-sem-engine.md)) |
| BC and BCa confidence intervals | `aw_pls_ci()` | `seminr`, `boot` | percentile limits bit for bit on 80 models ([ADR-0007](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0007-pls-sem-confidence-intervals.md)) |
| PLSpredict, Q²predict, CVPAT | `aw_predict_pls()`, `aw_q2_predict()`, `aw_assess_cvpat()` | `seminr`, `seminrExtras` | bit for bit ([ADR-0008](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0008-pls-predict.md)) |
| Two PLS-SEM models predicted from the same folds * | `aw_assess_cvpat_compare(same_folds = TRUE)` | `seminr`'s own predictions of each model | the same losses; a model compared with itself has a difference of 0 ([specification](https://github.com/bashar-al-agha/arwad/blob/main/spec/methods/cvpat-pair/README.md)) |
| MICOM, permutation test, PLS-MGA * | `aw_test_micom()`, `aw_test_mga_perm()`, `aw_estimate_pls_mga()` | `cSEM`, `seminr` | PLS-MGA bit for bit; MICOM and the permutation test within 3.3e-15 of `cSEM` ([ADR-0009](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0009-micom-and-mga.md)) |
| FIMIX-PLS * | `aw_assess_fimix()`, `aw_assess_fimix_compare()` | `seminrExtras` | bit for bit on 159 models; MDL5 as in the literature ([ADR-0010](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0010-fimix-pls.md)) |
| PLS-POS * | `aw_assess_pos()`, `aw_assess_pos_compare()`, `aw_pos_segments()` | `seminrExtras` | bit for bit on 159 models; deliberate differences documented ([ADR-0015](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0015-pls-pos.md)) |
| CTA-PLS * | `aw_assess_cta()` | `seminrExtras` | bit for bit on 159 models ([ADR-0011](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0011-cta-pls.md)) |
| Gaussian copula (endogeneity) * | `aw_assess_copula()` | Liengaard et al. (2025); `nortest` | no R reference: follows the paper ([ADR-0012](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0012-gaussian-copula.md)) |
| IPMA, NCA, cIPMA * | `aw_assess_ipma()`, `aw_assess_nca()`, `aw_assess_cipma()` | `seminrExtras` | bit for bit, with two documented last-bit gaps ([ADR-0013](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0013-ipma.md), [ADR-0014](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0014-nca.md)) |
| Data envelopment analysis (CCR, BCC) and its bootstrap * | `aw_dea()`, `aw_boot_dea()` | `Benchmarking`, `deaR`, exact fractions | within 1e-9 on 60 data sets, every score proved optimal ([ADR-0016](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0016-dea.md)) |
| Panel models: fixed and random effects, clustered standard errors, Hausman test, bootstrap over units * | `aw_panel()`, `aw_panel_vcov()`, `aw_panel_tests()`, `aw_hausman()`, `aw_boot_panel()` | `plm` | within 1e-9 on 60 panels, and on every resample; deliberate differences documented ([ADR-0017](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0017-panel-models.md)) |
| Panel studies with few units: wild cluster bootstrap, jackknife, units that count * | `aw_panel_wild()` | refits with `lm()`; `fwildclusterboot`, `summclust` | every draw within 1e-9; the same p-values ([ADR-0018](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0018-few-units.md)) |
| Panel conclusions over all defensible models * | `aw_panel_robustness()` | a version written out by hand; simulations | the same adjusted p-values; no reference package ([ADR-0019](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0019-panel-robustness.md)) |
| Conclusion checks (experimental) * | `aw_ordinal_items()`, `aw_measurement_robustness()`, `aw_latent_robustness()`, `aw_path_robustness()` | simulations and a real questionnaire | new methods, no reference package ([results](https://github.com/bashar-al-agha/arwad/tree/main/research/measurement)) |
| Interrupted time series: did a change have an effect? * | `aw_its()` | `nlme::gls`; simulations | the same estimates; false findings in 4% to 8% of series without a change ([ADR-0021](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0021-interrupted-time-series.md)) |
| ARIMA models, their choice and forecasts * | `aw_arima()`, `aw_arima_select()`, `predict()`, `aw_forecast_check()` | the multivariate normal distribution; `stats::arima` | likelihood within 1e-9 per value; the same results where `arima()` is right ([ADR-0020](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0020-arima.md)) |
| GARCH models of volatility: tests of their effects, forecasts, value at risk * | `aw_garch()`, `predict()`, `aw_garch_check()` | the published benchmark; `tsgarch`, `rugarch`; simulations | all digits of the benchmark, the same maxima; false findings in 1% to 7% of series without an effect ([ADR-0022](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0022-garch.md)) |
| Meta-analysis: random effects (REML), several effects per study, moderators, publication bias * | `aw_effect()`, `aw_meta()`, `predict()`, `plot()` | `metafor`, `clubSandwich`; simulations | within 1e-9 on 500 random meta-analyses; false findings in at most 6% of meta-analyses without an effect ([ADR-0023](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0023-meta-analysis.md)) |

\* In the development version on GitHub, not in release 0.2.0.

## Install

The line at the top of this page installs the development version with all its analyses, compiled and ready: on Windows and macOS no other tool is needed, on Linux only the C compiler that R uses for packages. [Goose](https://github.com/aardappel/goose) is needed only to compile functions of your own with `aw_compile()`. Step by step: [Get started](articles/get-started.html).

## Status

This site documents the development version on GitHub (0.2.0.9000); see [what is new and what comes next](articles/progress.html) and the [changelog](news/index.html). The latest archived release is **0.2.0** (24 November 2026). Phase 1, the compiler slice, is complete; all eight engines of phase 2, the statistical engines, are in the development version ([roadmap](https://github.com/bashar-al-agha/arwad/blob/main/docs/ROADMAP.md)).

## Cite

> Al Agha, B. (2026). *Arwad: R, compiled* (Version 0.2.0) [Computer software]. Zenodo. <https://doi.org/10.5281/zenodo.24496190>

[10.5281/zenodo.23725077](https://doi.org/10.5281/zenodo.23725077) always points to the newest release. GitHub's *Cite this repository* button reads the same details from [`CITATION.cff`](https://github.com/bashar-al-agha/arwad/blob/main/CITATION.cff).

Arwad is developed by Dr. Bashar Al Agha ([ORCID 0009-0004-5178-2345](https://orcid.org/0009-0004-5178-2345)) under the [Apache License 2.0](https://github.com/bashar-al-agha/arwad/blob/main/LICENSE).

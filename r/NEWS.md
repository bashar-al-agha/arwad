# arwad 0.2.0.9000

* `aw_assess_cvpat_compare()` now accepts an optional `case_ids` list.
  Save the keys for each model in fitted row order. Arwad checks the keys,
  target indicator assignments, modes and observed values before resampling.
  Calls without keys retain the existing behaviour.

* `aw_assess_cvpat_compare()` also accepts `same_folds = TRUE`: both models predict
  each case from the same training cases, as Liengaard et al. (2021) describe the
  test. `seminrExtras` draws new folds for the second model, and with 10 folds even
  a model compared with itself then differs from itself with p < 0.05 in 17 to 19 of
  100 simulated surveys. The default keeps the numbers of `seminrExtras`, and a
  message says so once in a session (ADR-0027).

* New `aw_glm_check()`: does a logistic or Poisson regression have estimates at all? If
  the predictors tell the outcome of some cases with certainty, for example because
  nobody in one group had the event, a coefficient has no finite estimate. `glm()` then
  reports the number at which it stopped, often near 20 with a huge standard error and a
  p-value near 1. That reads like "no effect", although the data say the opposite, and
  often there is no warning. `aw_glm_check()` proves from the data whether finite
  estimates exist, and the proof is in the result, so that anybody can check it. For a
  coefficient without one it says whether it grows or falls without end, and gives a
  limit and a p-value that also hold in small groups. It also says how far the
  coefficients are from the maximum of the likelihood and which predictors are
  combinations of others. In experiments with two equal groups its p-values found a
  difference that is not there in at most 3.7% of the studies, the usual comparison with the
  chi-squared distribution in up to 8.5%. It is the first check that follows a specification
  (`spec/methods/glm`), whose laws GitHub tests on random data after every change with a
  program written in another language, Blood (ADR-0025). Guide:
  <https://arwad.dev/articles/logistic-regression.html>.

* arwad can be installed with one line, and its own engines come compiled:
  `install.packages("arwad", repos = c("https://arwad.dev", getOption("repos")))`.
  They run at once, without Goose and, on Windows and macOS, without a C compiler. In a
  new installation the first `aw_garch()` takes 0.7 seconds instead of 49, the first
  `aw_arima()` 0.2 instead of 24, with the same results to the last bit. GitHub builds
  the packages after every change, with `scripts/engines.R`, and runs all tests with them,
  without Goose, on Linux, macOS and Windows; the website offers those of the last check
  that passed. The package in the repository has no compiled engines: there they are still
  built at their first call. Goose stays necessary for functions of your own
  (`aw_compile()`) (ADR-0024).

* New `aw_meta()`: what do the studies on a question say together? The mean effect of a
  random-effects model (REML), the effect to expect in a new study, how much the studies
  differ, and which of their properties (`moderators`) explain it, for studies with one or
  several effects each. The estimates are those of `metafor`, the robust tests for
  moderators that differ within studies those of `clubSandwich`, combined with a wild
  bootstrap: the more careful one counts. The limits and p-values also hold with few
  studies: in simulated meta-analyses of 3 to 20 studies without an effect, the usual
  method finds one in up to 34% of the cases, that of Hartung and Knapp in up to 26%, and
  `aw_meta()` in at most 6%. The checks repeat the analysis with every heterogeneity that
  fits the data, without each study, for subsets of the studies and without the normal
  distribution, look for a bias from small or unpublished studies, and the verdict says in
  words whether the conclusion holds. `plot()` draws forest and funnel plots in greyscale.
  Studies with one effect each need no compiler (ADR-0023).

* New `aw_effect()`: effects and their variances from means, counts, correlations or t
  values, for ten measures, as `metafor::escalc()` calculates them, with a measure of the
  studies' sizes that does not contain the effect.

* New `aw_garch()`: how does the volatility of a series move, and what changes it?
  GARCH, GJR-GARCH and EGARCH models with ARMA terms, regressors in the mean and in
  the variance (did a rule calm the market?), the volatility in the mean (is risk
  rewarded?), and normal or Student's t shocks. Estimates and standard errors are
  those of the published benchmark for GARCH software. In simulated series of 500 to
  2,000 values without an effect, the usual test with robust standard errors finds
  one in 3% to 21% of the cases; `aw_garch()` takes its p-values and limits from
  simulated series of the model without the effect, and is wrong in 1% to 7%. The
  search keeps away from the false peaks of the EGARCH likelihood, and the
  persistence of a GJR model counts the share that falls have in the shocks. The
  checks repeat the analysis with another distribution, other orders, another mean
  and without the largest shocks, and the verdict says in words whether the
  conclusion holds (ADR-0022).

* New `aw_garch_check()`: is a volatility forecast any good? It replays the past,
  compares the forecasts with a constant variance and with a moving average, and
  counts how often the values fell below the value at risk. `predict()` gives the
  expected values of the next periods, their volatility and their limits.

* New `aw_its()`: did a law, a price or a treatment change the course of a series?
  Interrupted time series (segmented regression) with autoregressive errors,
  restricted maximum likelihood, and p-values and confidence intervals from
  simulated series. Series of 24 to 100 values without any change show how often a
  method finds one at the 5% level: least squares in up to half of the cases,
  Newey-West standard errors and `arima()` far too often as well, `aw_its()` in 4%
  to 8% when its model of the autocorrelation is right. The checks test that: they
  repeat the analysis with the other error models that fit and without each single
  value, ask whether the series itself places the change at this date and whether
  the earlier course was a line, and the verdict states the conclusion in words.
  `plot()` draws the course with and without the change (ADR-0021).

* New `aw_arima()`: ARIMA models with seasons, regressors and missing values at the
  maximum of the exact likelihood, with a compiled search from many starting points.
  Where `stats::arima()` is right the two agree. In 245 models of 27 series that ship
  with R, `arima()` stopped with an error for 8, reported a likelihood that is not
  that of its coefficients for 16, and stopped below the maximum for 47
  (`research/arima/`). `predict()` includes the uncertainty of the mean and of the
  regression coefficients (ADR-0020).

* New `aw_arima_select()`: the best ARIMA model by the AICc among all orders up to
  the limits, each estimated. It also decides by the likelihood whether to model the
  values or their changes, instead of a unit-root test beforehand, and says when the
  series hardly tells.

* New `aw_forecast_check()`: is a forecast better than repeating the last value, or
  last year's? It forecasts again from every point of the later part of the series,
  each time estimated from the values before, and reports the errors, a test of the
  difference, and how often the intervals held. The usual test of two forecasts finds
  a difference that is not there in 10% to 28% of the cases when the forecasts cover
  two to five times the periods ahead; the test here in 4% to 5%.

* `nlme` joins Suggests, for the agreement tests.

* New `aw_panel()`, `aw_panel_vcov()`, `aw_hausman()`, `aw_panel_tests()` and
  `aw_boot_panel()`: panel models with fixed effects (units, periods or both),
  random effects (Swamy & Arora, 1972), the between model and pooled least
  squares, for balanced and unbalanced panels; clustered, two-way clustered and
  Driscoll-Kraay standard errors; the F, Breusch-Pagan and Hausman tests; and a
  compiled bootstrap over units. Argument names and results are those of `plm`
  2.6-7 (within 1e-9 on 60 simulated panels), and every resample of the
  bootstrap has the estimates of `plm()`. 1,000 resamples of a
  random-effects model with 100 units took 0.04 s on one core against
  40.0 s for a loop over `plm()`, and of a fixed-effects model 0.02 s
  against 10.5 s, or 0.11 s for a hand-written loop over `.lm.fit()`
  (`bench/phase2/REPORT.md`, §3h). In unbalanced panels, two results of `plm`
  depend on the mean of the response, the R-squared of random effects and the
  regression form of the Hausman test; Arwad's do not. The Hausman tests
  compare the regressors that differ between units and leave out year dummies,
  which `plm` counts; with them its tests are unreliable. A Hausman statistic
  that is not defined gives a message instead of a p-value (ADR-0017). `plm`
  joins Suggests, for the agreement tests.

* New `aw_panel_wild()`: panel models with few units. For each regressor it gives
  the p-value and the confidence interval of the wild cluster bootstrap (WCR-S,
  or the classic WCR-C), the jackknife standard error, the number of units that
  count and the estimates without each unit. In simulated panels with 5 to 20
  units, the usual clustered test at the 5% level found an effect that was not
  there in 7% to 10% of the cases, the bootstrap in 4% to 6%. When one or
  two units carry the estimate, a sentence says so. Every draw equals a refit
  with `lm()` within 1e-9, and the p-values are those of `fwildclusterboot`
  0.13.0 (ADR-0018).

* New `aw_panel_robustness()`: does the conclusion hold in every defensible
  model? It estimates the main model with every combination of the terms that
  might be left out, and other models on request, and gives the interval that
  contains the true value if any one of them is right, the p-value of the best
  model corrected for the choice, the estimates without each unit and each
  period, and one sentence with the verdict. `plot()` draws the specification
  curve for print. In simulated panels without any effect, the best of 32 models
  was significant in 24% to 28% of the cases, with the correction in 5% to 6%
  (ADR-0019).

* Compiled loops over real numbers are faster, most of all on Windows, with the
  same results: a matrix product written as three loops takes 2.9 instead of 8.1
  nanoseconds per step, a sum of products 1.5 instead of 5.8. Engines that spend
  their time in matrix routines gain little (the DEA bootstrap 14%).

* The first call of an engine on a computer, which builds its native code, waits
  less: 14 s instead of 47 s for the PLS-SEM bootstrap on our laptop. The
  generated C code left a function in up to a thousand places, and each repeated
  the release of all its vectors; now these places share one exit (`aw_stop()` in
  the runtime).

* `aw_boot_glm()` no longer stops with "object '.Random.seed' not found" in a
  session in which nothing random has run yet. Release 0.2.0 has this error;
  `set.seed()` before the call avoids it.

* New `aw_dea()` and `aw_boot_dea()`: data envelopment analysis (CCR and BCC;
  constant, variable, decreasing and increasing returns to scale; input and
  output orientation) and the smoothed bootstrap of Simar & Wilson (1998),
  compiled replacements for `Benchmarking::dea()` and `dea.boot()` with their
  argument names and results. Scores agree with `Benchmarking` 0.33 within
  1e-9, and the bootstrap draws the same random numbers and gives the same
  replicates; in the few programs where the two differ by more, exact
  arithmetic confirms Arwad's score. Every score is proven from the data
  before it is returned; when amounts are too many orders of magnitude apart
  for that, a message names the unit. 2,000 replicates for 100 units took
  4.3 s on one core against 34.9 s for `dea.boot()`, 8.1 times faster
  (`bench/phase2/REPORT.md`, §3g). Missing values and negative amounts that
  DEA cannot use stop with a message that names the units, the bootstrap also
  works for increasing returns, and its default is 2,000 replicates instead of
  200 (ADR-0016). `Benchmarking` joins Suggests, for the agreement tests.

* `aw_boot_ols()` has `weights`, for weighted least squares: every replicate
  has the coefficients of `lm(weights = )` on its cases, bit for bit.

* `cores` above 1 now also works on Windows when arwad is installed in a
  library that a new R process does not search: the worker processes use the
  library paths of the session.

* Two processes that build the same function at the same time no longer give a
  warning.

* New `aw_estimate_pls_mga()`: PLS multigroup analysis (PLS-MGA; Henseler,
  Ringle & Sinkovics, 2009), a compiled replacement for
  `seminr::estimate_pls_mga()` with its arguments and defaults. Each group is
  estimated as `seminr` estimates it and bootstrapped with the compiled
  engine of `aw_boot_pls()`, and the comparison of the two bootstrap
  distributions is compiled; the result and the random-number state after the
  call are identical to `seminr` 2.6.0's on the PLS-SEM test models. When
  resamples are left out, both groups use their first `min(B1, B2)`
  bootstrap estimates, as `seminr` does (ADR-0009). Unlike `seminr` 2.6.0,
  which stops with an internal error in these cases, a model with a single
  path gets its table, and a group whose bootstrap keeps no resample ends
  with a message that says so.

* New `aw_test_micom()`: measurement invariance of composites (MICOM;
  Henseler, Ringle & Sarstedt, 2016), which the PLS-SEM protocol requires
  before any multigroup analysis. For two groups it reports Step 2
  (compositional invariance) and Step 3 (equal composite means and
  variances) as permutation tests, 5,000 permutations by default, and a
  verdict per construct: full, partial or no invariance. The pooled sample,
  both groups and every permutation are estimated as `seminr` estimates them,
  the permutations with the compiled PLS-SEM engine; on the Primer's
  corporate-reputation model, 5,000 permutations took 6 to 8 seconds on the
  development laptop (not a formal benchmark). The
  permutations follow `aw_boot_pls()`'s random-number contract. A reflective
  construct enters as the Mode A composite of its indicators. Step 2 differs
  from `cSEM::testMICOM()`, which applies the weights to unstandardized data
  (its `c` changes with the units of the indicators); `cSEM` 0.6.1 also
  compared other cases in Step 3 when the data were not sorted by group,
  which 0.7.1 no longer does. ADR-0009 lists the differences. `cSEM` joins
  Suggests, for the agreement tests.

* New `aw_test_mga_perm()`: the permutation test of Chin & Dibbern (2010)
  for the path coefficients of two groups, which the PLS-SEM protocol
  requires after MICOM. As in `cSEM::testMGD()`, the permuted groups are
  drawn from the data with each group's indicators standardized within the
  group, and the two-sided p-value is `(k + 1) / (R + 1)` (Phipson & Smyth,
  2010); 5,000 permutations by default, with `aw_boot_pls()`'s random-number
  contract. Both groups and every permutation are estimated as `seminr`
  estimates them (consistent PLS and two-stage interaction terms included),
  the permutations with the compiled PLS-SEM engine; on the Primer's
  corporate-reputation model, 5,000 permutations took about 5 seconds on the
  development laptop (not a formal benchmark). MICOM and the permutation test
  now share their checks and their permutation code.

* New `aw_assess_fimix()` and `aw_assess_fimix_compare()`: FIMIX-PLS (Hahn,
  Johnson, Herrmann & Huber, 2002), the check for unobserved heterogeneity
  that the PLS-SEM protocol runs routinely, as drop-ins for
  `seminrExtras::assess_fimix()` and `assess_fimix_compare()` 1.0.4: the same
  arguments, defaults, warnings and random-number state, and the same
  `fimix_analysis` and `fimix_comparison` objects, bit for bit on the 159
  PLS-SEM test models except the MDL5 criterion (below). Each EM iteration's regressions and normal densities
  run as compiled code; the exponentials stay R's vector code, because on
  Windows R's vector `exp()` rounds some arguments near 0 differently from
  the C library's (ADR-0010). Where `seminrExtras` stops inside its own code
  (`max_iter = 0`, `stop_criterion = NA`), Arwad refuses the argument with a
  message. MDL5 is the FIMIX-PLS literature's, matching published SmartPLS 4
  output,
  `-2 * lnL + 5 * n_parameters * log(N)`; `seminrExtras` 1.0.4 penalises each
  parameter by log(N) / 2 instead, a tenth of that (ADR-0010, decision 6).

* New `aw_assess_pos()`, `aw_assess_pos_compare()` and `aw_pos_segments()`:
  PLS-POS, prediction-oriented segmentation (Becker, Rai, Ringle & Voelckner,
  2013), which looks for unobserved heterogeneity without distributional
  assumptions, as drop-ins for `seminrExtras::assess_pos()`,
  `assess_pos_compare()` and `pos_segments()` 1.0.4: the same arguments,
  defaults, messages, warnings and random-number state, and the same
  `pos_analysis` and `pos_comparison` objects, bit for bit on all 153 of the
  159 PLS-SEM test models for which `seminrExtras` finds a solution. The
  search re-estimates the model on two segments for every case it tries to
  move; those estimations run in the compiled PLS-SEM engine, which has a new
  output mode for them (path coefficients and R-squared). When the last
  segment alone cannot be estimated after a start's first reassignment,
  `seminrExtras` stops with "subscript out of bounds"; Arwad gives that start
  up, as it does for any other segment. Search settings of the wrong type
  (`nstart = "2"`), which `seminrExtras` coerces or fails on, are refused with
  a message (ADR-0015, decision 5).

* New `aw_assess_cipma()`: the combined importance-performance map analysis
  (cIPMA; Hauff et al., 2024), IPMA with NCA of the same constructs, a
  drop-in for `seminrExtras::assess_cipma()` 1.0.4 ("Top priority",
  "Bottleneck risk", "Important driver", "Low priority").

* New `aw_assess_nca()`: necessary condition analysis (Dul, 2016) on
  PLS-SEM construct scores, a drop-in for `seminrExtras::assess_nca()`
  1.0.4: CE-FDH and CR-FDH ceilings, the permutation test, bottleneck tables
  and necessary predictors, bit for bit on the 509 targets of the 159
  PLS-SEM test models except the last bits of the CR-FDH effect sizes
  (equal within 1e-13; ADR-0014). The step toward cIPMA.

* New `aw_assess_ipma()`: importance-performance map analysis (Ringle &
  Sarstedt, 2016), a drop-in for `seminrExtras::assess_ipma()` 1.0.4 with
  the same `cipma_analysis` object, messages and warnings, bit for bit on
  the 159 PLS-SEM test models. Where only two constructs remain,
  `seminrExtras` stops with an internal error and Arwad returns the
  analysis (ADR-0013).

* New `aw_assess_copula()`: the Gaussian copula approach to endogeneity in
  PLS-SEM (Park & Gupta, 2012; Hult et al., 2018) with the adjusted ECDF
  estimator and general framework of Liengaard et al. (2025), which the
  PLS-SEM protocol prescribes: copula control functions for the paths named
  endogenous, accounting for the equation's other continuous regressors and
  for discrete ones, OLS with an intercept, 5,000 bootstrap resamples by
  default (`aw_boot_pls()`'s resamples, each re-estimated by the compiled
  engine), a bootstrapped Wald test of the copula terms, and Cramer-von
  Mises and Anderson-Darling tests of the regressors' non-normality (equal
  to `nortest`'s). No R package offers it for PLS-SEM, so it follows the
  paper (ADR-0012); a comparison with SmartPLS is open.

* New `aw_assess_cta()`: CTA-PLS, confirmatory tetrad analysis (Gudergan,
  Ringle, Wende & Will, 2008), which tests whether a construct's indicators
  are consistent with a reflective measurement model, as a drop-in for
  `seminrExtras::assess_cta()` 1.0.4: the same arguments, defaults, messages,
  warnings and random-number state, and the same `cta_analysis` object, bit
  for bit on the 159 PLS-SEM test models, including the borrowing of
  indicators by constructs with two or three and the re-estimation of the
  model in every replicate when a higher-order construct is tested. The
  bootstrap of the indicator covariances is compiled: with the defaults
  (5,000 replicates), 1.3 s instead of 20.1 s on the Primer's
  corporate-reputation model (development laptop, one run, not a benchmark).
  Unlike `seminrExtras` 1.0.4, which labels them "Mode B (formative)", Arwad
  treats the common factors of `seminr::reflective()` as reflective (they may
  borrow and lend indicators) and labels Mode A higher-order constructs
  "Mode A (reflective) [HOC]" (ADR-0011, decision 6; reported upstream).
  Where `seminrExtras` stops inside its own code, or returns results that
  are no test (`alpha` outside 0 to 1), Arwad refuses the argument with a
  message.

* The compiler handles `dnorm(x, mean, sd, log)`, through the C function
  R's own `dnorm()` calls, so compiled normal densities equal R's on every
  platform (corpus part 6).

* Experimental `aw_measurement_robustness()` checks whether prespecified
  score correlations clear a minimum effect across item omissions and
  correlated measurement errors. It reports the first unsupported error
  level and the limiting omission for each budget. Choose Gaussian scores
  or bounded numeric ratings. The conclusions depend on external reliability
  floors and concern marginal associations only.

* Experimental `aw_latent_robustness()` bounds a directed two-factor
  correlation when some indicators may be invalid. It reports the item
  pairs supporting each bound and flags incompatible candidates. This
  method assumes a congeneric measurement model for the valid items.

* Experimental `aw_path_robustness()` gives joint outer intervals for
  standardized direct, indirect and total associations in a three-factor
  model. All paths use the same proposed invalid items. The result
  identifies the exclusions behind each endpoint and flags potentially
  singular regressions.

* Experimental ordinal association diagnostics. Given one pair of ordered
  items, `aw_ordinal_bounds()` bounds latent Kendall tau. `aw_ordinal_audit()`
  accounts for a known number of missing records and a specified maximum
  number of potentially miscoded records. `aw_ordinal_items()` accepts
  aligned ordered factors. The functions use base R and leave PLS estimation
  and compilation unchanged.

# arwad 0.2.0

Second citable release (24 November 2026), archived on Zenodo:
<https://doi.org/10.5281/zenodo.24496190>.

* PLS-SEM as the PLS-SEM Primer uses it, beyond the bootstrap of 0.1.0, each
  part bit-identical to seminr or seminrExtras on the models in the test set:
  consistent PLS for `reflective()` constructs (matched to seminr 2.6.0 and
  2.5.0), BCa confidence intervals with a compiled jackknife, two-stage
  interaction terms (moderation), PLSpredict (`aw_predict_pls()`), the
  cross-validated predictive ability test (`aw_assess_cvpat()`,
  `aw_assess_cvpat_compare()`) and Q²predict (`aw_q2_predict()`).
* Measured on one laptop (`bench/phase2/REPORT.md`): 10,000 bootstrap
  resamples with consistent PLS 8.5 times and with a two-stage interaction
  term 6.8 times faster than `seminr::bootstrap_model()` on four cores;
  PLSpredict with 10 folds and 10 repetitions 12.2 times faster than
  `seminr::predict_pls()`, and CVPAT 8.5 times faster than
  `seminrExtras::assess_cvpat()`.
* Licence: the Apache License 2.0 from 0.1.0.9005 on; v0.1.0 remains
  available under the MIT licence.
* The development entries below give the details.

# arwad 0.1.0.9008

* `aw_predict_pls()`, `aw_assess_cvpat()` and `aw_assess_cvpat_compare()` now
  run the compiled PLS-SEM kernel in a fold-only mode (`wonly = 2L`) that
  returns weights, loadings, path coefficients and status while skipping total
  effects and HTMT, which cross-validated prediction does not use. Bootstrap
  and BCa jackknife runs keep the full kernel mode unchanged, and every
  cross-validated prediction and CVPAT table remains bit-identical (ADR-0008,
  amendment of 23 November 2026).
* `aw_q2_predict()` now skips `NA` prediction rows (such as inadmissible
  consistent-PLS folds returned by `seminr` 2.6.0) using the same matched
  complete-case mask on both the PLS numerator and the training-fold IA
  denominator, and emits a warning naming the omitted cases (ADR-0008,
  amendment of 23 November 2026).
* Measured on the PLS-SEM Primer's extended corporate reputation model with
  10 folds and 10 repetitions (`bench/phase2/REPORT.md`, §3e and §3f, 24
  November 2026): `aw_predict_pls()` took 0.48 s against 5.87 s for
  `seminr::predict_pls()` (12.2 times faster; leave-one-out 7.0 times), and
  `aw_assess_cvpat()` took 1.18 s against 10.02 s for
  `seminrExtras::assess_cvpat()` (8.5 times faster), with identical results.

# arwad 0.1.0.9007

* New `aw_assess_cvpat()` and `aw_assess_cvpat_compare()`: the
  cross-validated predictive ability test (CVPAT; Liengaard et al., 2021;
  Sharma et al., 2023), compiled replacements for
  `seminrExtras::assess_cvpat()` and `seminrExtras::assess_cvpat_compare()`
  with their arguments and defaults. The cross-validated predictions come from
  the compiled PLSpredict of `aw_predict_pls()` and the bootstrap of the loss
  differences runs as native code. The tables, `Boot T value` and
  `Boot P Value` included, and the random-number state after the call are
  identical to `seminrExtras` 1.0.4 on the models of composites in the test
  set. As in `seminrExtras`, the indicator-average benchmark predicts with the
  item means of the whole sample. `testtype = "less"`, on which
  `seminrExtras` 1.0.4 fails, gives the lower-tail p-value. Models outside the
  native subset go to `seminrExtras` when it is installed (ADR-0008, amendment
  of 13 November 2026).
* New `aw_q2_predict()`, and `q2_predict` in the result of `aw_predict_pls()`:
  Q²predict of each predicted indicator, one minus the PLS model's sum of
  squared out-of-sample errors over that of the training-fold item means
  (Shmueli et al., 2016, 2019).

# arwad 0.1.0.9006

* New `aw_predict_pls()`: PLSpredict (k-fold cross-validated prediction), a
  compiled replacement for `seminr::predict_pls()` with its arguments and
  defaults. It draws the same folds from the same random-number stream,
  estimates every training set with the compiled PLS-SEM kernel (on several
  cores if asked), and returns `predict_pls()`'s object bit for bit, so
  `summary()` reports the same RMSE and MAE for the PLS model and the
  linear-model benchmark. Identical to `seminr` 2.6.0 on all 79 models of
  composites in the test set, with earliest and direct antecedents, 5 to 10
  folds, repetitions and leave-one-out, under R's reference BLAS and under
  OpenBLAS (as R uses it on Linux), whose rounding depends on the shape of
  each matrix product: Arwad forms the products in the shapes `seminr`
  uses. On the Primer's extended corporate reputation model, 10 folds and
  10 repetitions take 0.67 s on one core against 7.70 s for `seminr`
  (11.5 times faster), leave-one-out 2.73 s against 12.49 s on four cores
  (4.6 times; `bench/phase2/REPORT.md`, section 3e). Models of composites (Mode A and
  Mode B) are native with `seminr` 2.6.0 or later; models with reflective
  constructs (which `seminr` 2.6.0 predicts with a different algorithm),
  interaction terms, and every call under earlier `seminr` versions go to
  `seminr` (ADR-0008).

# arwad 0.1.0.9005

* Licence: from this version on, Arwad is released under the Apache License
  2.0 (ADR-0003, amendment of 2 November 2026). The licence adds a patent
  licence from every contributor, states that it grants no right to the
  name "Arwad", and asks redistributors to keep the `NOTICE` file. Every
  earlier version, the v0.1.0 release included, remains available under the
  MIT licence.

# arwad 0.1.0.9004

* `aw_boot_pls()`: the first stage of a model with two-stage interaction
  terms now stops after its weights, which are all the second stage uses.
  The loadings, paths, total effects and HTMT it no longer computes were
  never used, so the results are unchanged, bit for bit. On the Primer's
  moderation model the first stage takes 18% less time and a resample of
  both stages 9% less (one core, 1,000 resamples, the same compiled kernel
  with and without the shortcut; ADR-0006, amendment "two-stage interaction
  terms").
* Benchmark (bench/phase2/REPORT.md, §3d, now three rounds of 10,000
  resamples, seminr's fastest against Arwad's median): 57.6 s on four cores
  against 390.1 s for seminr 2.6.0 on the same cores, 6.8 times faster, and
  3.2 times from one core, with identical arrays. The 4.0 times given for
  0.1.0.9003 came from a single round in which the four workers were
  unusually slow (0.78 of the one-core time, against 0.47 in the three
  rounds); the shortcut above saves about 9% of a resample, and the rest of
  the difference is that round's variation.

# arwad 0.1.0.9003

* `aw_boot_pls()` runs models with two-stage interaction terms (moderation:
  `interaction_term(iv, moderator, method = two_stage)`, seminr's default,
  and `quadratic_term()`) natively, in models of Mode A and Mode B
  composites. As seminr does, every resample is estimated twice: the model
  without its interaction terms first (always with `maxIt = 300` and
  `stopCriterion = 7`), then the full model, in which each term's indicator
  is the product of the first stage's scores and the term's score keeps
  that product's standard deviation. On 34 test models (the Primer's
  corporate reputation model with switching costs moderating CUSA -> CUSL,
  ECSI variants, a quadratic term and 24 synthetic models) the estimates and
  bootstraps are bit-identical to seminr 2.6.0 and 2.5.0 (HTMT within four
  units in the last place). BCa intervals work for these models too.
  Product-indicator and orthogonal terms, and consistent PLS with
  interaction terms, are still handed to seminr (ADR-0006, amendment
  "two-stage interaction terms").
* Benchmark (bench/phase2/REPORT.md, §3d): 10,000 resamples of the Primer's
  corporate reputation model with switching costs moderating CUSA -> CUSL
  took 97.7 s on four cores against 386.9 s for seminr 2.6.0 on the same
  cores, 4.0 times faster (one round; 3.1 times from one core), with
  identical arrays. The gain is smaller than for models without an
  interaction term because every resample is estimated twice; the first
  stage still computes loadings, paths and HTMT that only the second needs,
  the next optimisation. Correction: the benchmark put one of its 45,000
  HTMT values four units in the last place from seminr's, so the entry
  above now says four units, the bound the tests check (it said two, from
  the 3-resample tests).

# arwad 0.1.0.9002

* `aw_pls_ci(type = "bca")`: bias-corrected and accelerated (BCa) intervals
  (Efron, 1987), which the PLS-SEM Primer names for bootstrap distributions
  with skewness beyond plus or minus 2. The acceleration comes from the
  jackknife, the model re-estimated on its n leave-one-out samples in one
  call of the compiled PLS kernel, which now takes the sample size from its
  index matrix (bootstrap results unchanged). The leave-one-out estimates
  equal `seminr::estimate_pls()` bit for bit (Mode A, Mode B, consistent
  PLS), and the limits equal Efron's formula; BCa intervals for the ECSI
  model took 0.43 s, against 4.7 s for the same jackknife with seminr.
  Models outside the native subset stop with the reason (ADR-0007,
  amendment).

# arwad 0.1.0.9001

* `aw_boot_pls()` follows the installed seminr, 2.5.0 or 2.6.0 (CRAN, 13
  October 2026), whose consistent PLS changed in two ways; both were matched
  by black-box tests (ADR-0006, amendment "seminr 2.6.0"). seminr 2.6.0
  treats composites as fully reliable (rho_A = 1), as Dijkstra and Henseler
  do, so path coefficients of models that mix `reflective()` and Mode A
  `composite()` constructs differ from 2.5.0's; and `bootstrap_model()`
  leaves out every resample whose solution is inadmissible (a rho_A above
  one, a reflective loading above one, a corrected construct correlation of
  one or more, an R-squared outside [0, 1], or a construct correlation
  matrix implied by the structural model whose smallest eigenvalue is below
  1e-8), and records `boots_requested` and `boots_dropped`. Under 2.6.0,
  `aw_boot_pls()` does the same, with the same counts. The CI now checks the
  package against both versions. Found when the CI of the consistent-PLS
  commit failed on all systems: CI installs the current CRAN release, this
  laptop still had 2.5.0.
* When `aw_boot_pls()` hands a model to seminr, it passes `nboot` as given,
  so the counts in the result keep its type, as when seminr is called
  directly (it passed an integer before), and it passes `cores`, as its
  documentation says (before, seminr chose the number of processes itself:
  all cores, which seminr 2.5.0 does even under `R CMD check`'s limit of
  two, and the new CI job with 2.5.0 failed there).
* Benchmark of consistent PLS (bench/phase2/REPORT.md, section 3c): the ECSI
  model with all seven constructs reflective, 10,000 resamples, took 20.0 s
  on four cores against 169.8 s for `seminr::bootstrap_model()` 2.6.0 on the
  same cores (8.5 times faster) and 26.1 s on one core (6.5 times faster);
  arrays identical, the same 3,679 resamples kept.

# arwad 0.1.0.9000

* `aw_boot_pls()` runs models with `reflective()` constructs as native code:
  Mode A weights followed by consistent PLS (PLSc; Dijkstra and Henseler,
  2015), the way seminr 2.5.0 applies it. Estimates and bootstrap arrays are
  bit-identical to seminr on the 46 test models with reflective constructs
  (all reflective, next to Mode A composites, next to Mode B constructs,
  single-indicator reflective constructs); HTMT stays within four units in
  the last place. Two seminr rules found by black-box tests are kept, so that
  the bootstrap belongs to the estimate seminr produced: in a model with a
  reflective construct the correction applies to every Mode A construct with
  two or more indicators, `composite()` ones included (the published method
  corrects only constructs modelled as common factors); and resamples for
  which consistent PLS is undefined (a negative rho_A) are left out, with
  `boots` counting the others and a message saying how many. Still handed to
  seminr: the factorial and centroid schemes, interaction terms,
  higher-order constructs and missing data.
* Fixed: the resamples are estimated with seminr's default `maxIt` (300) and
  `stopCriterion` (7), as `bootstrap_model()` does whatever the model was
  estimated with. Until now `aw_boot_pls()` used the model's own settings,
  which gave numbers different from seminr's for a model estimated with
  another `stopCriterion`, or for a resample needing more than 300
  iterations. The published comparisons and benchmarks met neither case
  (their arrays were identical to seminr's).
* With fewer than two usable resamples (for example `nboot = 1`),
  `aw_boot_pls()` hands the model to `bootstrap_model()`, which stops, as it
  does when called directly; before, it returned a one-resample bootstrap.

# arwad 0.1.0

First citable release (28 October 2026), archived on Zenodo:
<https://doi.org/10.5281/zenodo.23725078>.

* `aw_compile()` compiles R functions written in a statistical subset
  (scalars, vectors and matrices, loops, R's random-number streams, BLAS and
  LAPACK through R's own libraries) to native code through Goose; whatever
  the native code does not model is re-run in GNU R. Bit-identical to GNU R
  across a 201-function corpus on Linux, macOS and Windows, and clean under
  AddressSanitizer.
* Statistical engines, each validated on at least 50 datasets:
  `aw_boot_ols()`, `aw_glm_fit()` and `aw_boot_glm()` (identical to
  `.lm.fit()` and `glm.fit()`), `aw_boot_pls()` (a drop-in for
  `seminr::bootstrap_model()` with Mode A and Mode B composites) and
  `aw_pls_ci()` (bias-corrected percentile confidence intervals).
* The development entries below record how the release came about.

# arwad 0.0.0.9015

* New `aw_pls_ci()`: bias-corrected percentile confidence intervals, the
  intervals the PLS-SEM Primer asks for, for every coefficient of a
  bootstrapped model (paths, total and total indirect effects, loadings,
  weights, HTMT) and for specific indirect effects, from `aw_boot_pls()` or
  `seminr::bootstrap_model()`. With `type = "percentile"` the limits are
  seminr's `summary()` limits, bit for bit; the bias correction is
  `boot::boot.ci()`'s with zero acceleration. Each table adds the bias and
  the skewness of the bootstrap values. Unlike seminr's `summary()`, the
  total indirect effects follow `alpha` too.
* Fixed: with `cores` above 1 on Windows, `aw_boot_pls()`'s worker processes
  ran the engine in GNU R (same results, about 9 times slower) when Goose
  was set only by `options(arwad.goose = )`. Workers now receive every
  `arwad` option and the Goose executable this session uses. The published
  benchmarks set Goose by environment variable and were not affected.

# arwad 0.0.0.9014

* `aw_boot_pls()` runs models with formative constructs
  (`composite(..., weights = mode_B)`) as native code, including the Primer's
  extended corporate reputation model; results are bit-identical to seminr
  (HTMT within four units in the last place, see below). Only `reflective()`
  (PLSc) models, other weighting schemes, interactions, higher-order
  constructs and missing data still go to seminr.
* `cov(X)` and `cor(X)` of one matrix compile, matched to GNU R bit for bit
  (R's `cor(X)` rounds differently from `cor(X, X)`).
* Correction: HTMT agrees with seminr to within four units in the last
  place, not two as stated since 0.0.0.9010. Measured over 1,000 resamples:
  the ECSI model has values up to 3 units apart, the Primer's extended
  corporate reputation model one value 4 units apart; about three in four
  values are identical. The test now checks the distance in units.

# arwad 0.0.0.9013

* `cov(m[, j], k[, i])` and `cor(m[, j], k[, i])` of matrix columns read the
  columns in place and keep each column's mean (and standard deviation) until
  the matrix is written again, so repeated calls skip repeated work; values
  stay R's, bit for bit. The PLS-SEM engine uses it: 1,000 resamples of the
  ECSI model in 2.06 s instead of 2.86 s on the benchmark laptop, results
  unchanged.
* The PLS-SEM kernel builds each regression's transposed design once.

# arwad 0.0.0.9012

* `aw_boot_pls()` is 1.8 times faster (loadings and HTMT from one covariance
  and one correlation matrix, compiled matrix forms of `cov()` and `cor()`),
  and `cores =` runs resamples in parallel processes with identical results.

# arwad 0.0.0.9011

* `m[, j] <- v` and `m[i, ] <- v` compile. A function or signature that runs
  in GNU R instead of native code now says so once, with the reason
  (`options(arwad.quiet = TRUE)` turns this off).

# arwad 0.0.0.9010

* Third Phase 2 engine: `aw_boot_pls()`, a compiled drop-in for
  `seminr::bootstrap_model()` (Mode A composites, path weighting scheme).
  Path coefficients, total effects, loadings and weights are bit-identical to
  seminr on 54 models; HTMT agrees to within two units in the last place.
* `colMeans()`, `cov()` and `cor()` compile, matched to GNU R bit for bit; on
  64-bit ARM, `cov()` and `cor()` call R's own routine.

# arwad 0.0.0.9009

* Second Phase 2 engine: `aw_glm_fit()` and `aw_boot_glm()`, iteratively
  reweighted least squares for binomial (logit), Poisson (log) and Gaussian
  (identity) models, compiled. Coefficients, deviance and iteration counts
  are bit-identical to `glm.fit()` on 55 designs for each family; every fit
  for which `glm.fit()` warns or errors is handed to `glm.fit()`, so warnings
  are R's too. Re-implemented from R's documentation and black-box tests.
* `fit <- .lm.fit(x, y, tol)` compiles, with `fit$coefficients`,
  `$residuals`, `$rank` and `$pivot`; rank-deficient designs now run
  natively, pivoted exactly as R pivots them.
* `drop()` compiles; so does `x[i] <- v` with an index vector and a value
  vector (zero indices dropped, value recycled, as in R).
* Fix: `x ^ 2` is computed as `x * x`, as R's arithmetic does; R's C
  function `R_pow()` can round squares differently on 64-bit Windows.
* Fix: `sqrt()` is always the processor's correctly rounded square root
  (units are built with `-fno-math-errno`); GCC could otherwise call the C
  library's `sqrt()`, which on Windows rounds some results differently.
* Fix: the portable build path (R CMD SHLIB) works on macOS again; R's
  `R_ext/Applic.h` is no longer included.

# arwad 0.0.0.9008

* First Phase 2 engine: `aw_boot_ols()`, a compiled case-resampling
  bootstrap of OLS coefficients, bit-identical to R running the same
  bootstrap; 43.7x faster than an `lm()` loop and 1.9x faster than an
  `.lm.fit()` loop on one laptop (bench/phase2/REPORT.md).
* `.lm.fit(x, y)$coefficients` and `$residuals` compile, through R's own
  LINPACK `dqrls`; validated bit for bit on 55 designs.
* `stats` added to Imports.

# arwad 0.0.0.9007

* Corpus grown to 201 functions (Phase 1 target: 200): `slice4.R` and
  `slice5.R` add statistics, estimators, numerical methods, finance and
  time series, linear algebra (IRLS logistic regression, Jacobi, LU), rank
  statistics, integer algorithms and simulation (bootstrap, permutation
  tests, Gibbs, Metropolis). All run natively and match GNU R bit for bit.

# arwad 0.0.0.9006

* `sample()` and `sample.int()` with and without replacement, drawing
  indices through R's own `R_unif_index()`; bootstrap resampling such as
  `mean(x[sample.int(n, replace = TRUE)])` now compiles and reproduces R's
  stream. Corpus: 92 functions.

# arwad 0.0.0.9005

* Compiler slice 3, random numbers: `runif()` and `rnorm()` draw from GNU
  R's own generators through its C API, between `GetRNGstate()` and
  `PutRNGstate()`, so values and the final `.Random.seed` are identical to
  R's. A call that bails out restores `.Random.seed` before R re-runs it.
* `floor()` and `ceiling()`.
* Corpus: 86 functions; seeded entries compare the generator state too.

# arwad 0.0.0.9004

* Compiler slice 2b, part 2: `%*%`, `crossprod()` and `solve()` through R's
  own BLAS (`dgemv`, `dgemm`, `dsyrk`) and LAPACK (`dgesv`, `dgecon`), so
  OLS as `solve(crossprod(X), crossprod(X, y))` compiles and matches R bit
  for bit. Units now link `$(LAPACK_LIBS) $(BLAS_LIBS)`.
* Compiled `+` and `*` select the result NaN in C as each platform's
  hardware does for R's operand order (arm64 favours signalling NaNs); the
  earlier `x + 0.0` quieting was optimised away by clang.
* Corpus: 79 functions.

# arwad 0.0.0.9003

* Compiler slice 2b, part 1, matrices: matrix arguments and locals,
  `matrix()`, `m[i, j]` read and write, rows and columns, `t()`, `nrow()`,
  `ncol()`, `dim()`, and elementwise arithmetic that keeps dimensions.
  Results are returned with their `dim` attribute.
* `mean()` now follows GNU R's algorithm, including its fallback to the sum
  of `x[i] / n` when the plain sum is not finite (found by CI on macOS
  arm64, where `long double` is `double`).
* Compiled `+` and `*` return a quieted `NA` or `NaN`, as R's arithmetic
  does; arm64 hardware otherwise favours R's signalling `NA_real_`.
* Corpus: 72 functions.

# arwad 0.0.0.9002

* Compiler slice 2a, vectors: vectorised arithmetic, comparison, logic and
  math with R's recycling; `c()`, `mean()`, `min()`, `max()`; `a:b`,
  `seq_len()`, `seq_along()` as values; index vectors and logical masks for
  reading and for assigning a single value. Corpus: 59 functions, all native
  and bit-identical to GNU R.

# arwad 0.0.0.9001

* First compiler slice (Phase 1): `aw_compile()` for double, integer and
  logical scalars and vectors, `if`/`for`/`while`/`repeat`, indexing and
  sub-assignment, and `length`, `numeric`, `integer`, `logical`, `sum`, `abs`,
  `sqrt`, `exp`, `log`, `is.na`.
* Guarded native execution: cases the native code does not model re-run the
  call in GNU R, so values, errors and warnings are R's (ADR-0005).
* `aw_explain()`, `aw_source()`, `aw_toolchain()`, `aw_cache_clear()`.
* Equivalence corpus of 39 functions, all native and bit-identical to GNU R.
* Compiled `+` and `*` keep the first operand's `NA` or `NaN`, as GNU R does,
  whatever operand order the C compiler picks (found by CI on Linux).
* Direct build path: R's compile and link commands are read once from a dry
  run of `R CMD SHLIB` and the Goose runtime is compiled once per toolchain,
  so a new signature builds in about 1 s instead of 4-5 s.
  `options(arwad.build = "shlib")` keeps the old path, which is also the
  fallback.
* Dispatch: the native unit of the previous call checks the argument types
  in C, cutting the per-call cost from about 33 us to 4.5 us.

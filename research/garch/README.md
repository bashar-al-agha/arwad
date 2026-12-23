# GARCH models: validation

Checks of `aw_garch()` and `aw_garch_check()` ([`r/R/garch.R`](../../r/R/garch.R)) beyond the unit tests, for
[ADR-0022](../../docs/adr/0022-garch.md).

- [`benchmark.R`](benchmark.R) compares the estimates and their standard errors with the published benchmark for GARCH
  software, and the maximum of the likelihood, the coefficients and the forecasts with those of the packages tsgarch and
  rugarch for four stock indices. Output: [`benchmark.log`](benchmark.log).
- [`tests.R`](tests.R) shows how often the usual t test and that of `aw_garch()` find an asymmetry, a risk premium or the
  effect of a regressor in series without one, how often the confidence limits contain the true value, and how often an
  effect is found. A quick method: one simulated series for each series, and one critical value for all series of a
  case. Output: [`tests.log`](tests.log).
- [`level.R`](level.R) runs the complete test, with 199 simulated series for each series, where `tests.R` shows the most
  false findings: the asymmetry in series of 500 values. Output: [`level.log`](level.log).
- [`false-peaks.R`](false-peaks.R) maximises the likelihood of EGARCH(1,1) as textbooks write it and counts the series
  whose highest peak is no estimate, because the variances of the model depend on the first one for ever.
  Output: [`false-peaks.log`](false-peaks.log).
- [`skewed.R`](skewed.R) shows how far the estimates move away from the truth when the shocks are skewed and the
  likelihood is that of Student's t, and how often `aw_garch()` notices it. Output: [`skewed.log`](skewed.log).
- [`residuals.R`](residuals.R) shows how often the tests of the residuals reject a model that is right, and that they
  notice one that is wrong. Output: [`residuals.log`](residuals.log).

Run from the repository root with an installed `arwad`, for example `Rscript research/garch/residuals.R`. `benchmark.R`
needs the packages tsgarch, rugarch, xts and fGarch (only for its data). `tests.R` runs in two parts that can run at the
same time, about an hour in all.

The agreement of the native code with the model written out in R, the edges of the parameter space and the wording of the
conclusions are in the unit tests, [`test-garch.R`](../../r/tests/testthat/test-garch.R).

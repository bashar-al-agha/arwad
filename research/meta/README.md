# Meta-analysis: validation

Checks of `aw_meta()` and `aw_effect()` ([`r/R/meta.R`](../../r/R/meta.R)) beyond the unit tests, for
[ADR-0023](../../docs/adr/0023-meta-analysis.md).

- [`tests.R`](tests.R) shows how often the usual tests and those of `aw_meta()` find a mean effect, an effect of a moderator
  or a funnel asymmetry that is not there, how often the limits for a new study miss its effect, and how wide the limits
  are, in 312 cases of 3 to 25 studies with one or several effects each. Output: [`tests.log`](tests.log).
- [`equivalence.R`](equivalence.R) compares estimates, standard errors, heterogeneity and the robust tests for few studies
  with `metafor` and `clubSandwich` on 500 random meta-analyses. Output: [`equivalence.log`](equivalence.log).
- [`verdicts.R`](verdicts.R) shows how often the verdict says that a conclusion is the same with other choices, that it
  needs all studies or has weak evidence, or that it depends on the choice. Output: [`verdicts.log`](verdicts.log).
- [`speed.R`](speed.R) measures many meta-analyses in one call against loops over `metafor::rma.uni()` and
  `metafor::rma.mv()`, after a check that the results are the same. Output: [`speed.log`](speed.log).

Run from the repository root with an installed `arwad`. `tests.R` can be divided: `PARTS=3 RESULTS=results Rscript
research/meta/tests.R 1`, then `2` and `3`, at the same time or one after the other; `RESULTS=results Rscript
research/meta/tests.R 0` prints the tables. It takes about four hours in all on a laptop.

The agreement with metafor and with the model written out in R is in the unit tests,
[`test-meta.R`](../../r/tests/testthat/test-meta.R).

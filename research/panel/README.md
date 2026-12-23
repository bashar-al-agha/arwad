# Panel models: validation

Checks of `aw_panel()` and its relatives ([`r/R/panel.R`](../../r/R/panel.R)) beyond the unit tests, for
[ADR-0017](../../docs/adr/0017-panel-models.md), [ADR-0018](../../docs/adr/0018-few-units.md) and
[ADR-0019](../../docs/adr/0019-panel-robustness.md).

- [`plm-origin.R`](plm-origin.R) shows what `plm` 2.6-7 and Arwad report for unbalanced random-effects panels when a
  constant is added to the response: R-squared, the regression form of the Hausman test with its rejection rate when
  random effects are true, and the classical Hausman statistic when it is not defined. Output:
  [`plm-origin.log`](plm-origin.log).
- [`hausman-periods.R`](hausman-periods.R) shows how often the Hausman tests of `plm` and Arwad reject random effects in
  models with year dummies, which `plm` compares and Arwad leaves out: when random effects are true, and when the unit
  effects are related to a regressor. Output: [`hausman-periods.log`](hausman-periods.log).
- [`few-units.R`](few-units.R) shows how often the clustered test, the jackknife and the wild cluster bootstrap of
  `aw_panel_wild()` ([ADR-0018](../../docs/adr/0018-few-units.md)) reject with 5 to 30 units, and with a reform in only a
  few of them: when there is no effect, and when there is one. Output: [`few-units.log`](few-units.log).
- [`choice.R`](choice.R) shows how often the best of 32 models is significant when there is no effect, with and without
  the correction of `aw_panel_robustness()` ([ADR-0019](../../docs/adr/0019-panel-robustness.md)), and how often the
  interval over 8 models contains the true value when half of them are wrong. Output: [`choice.log`](choice.log).

Run from the repository root, for example `Rscript research/panel/plm-origin.R` (the first
two need `plm`, all an installed `arwad`).

The agreement with `plm` on 60 simulated panels, the bootstrap against `plm()` on the same resamples and the hard data
are in the unit tests, [`test-panel.R`](../../r/tests/testthat/test-panel.R); run times are in the
[benchmark report](../../bench/phase2/REPORT.md).

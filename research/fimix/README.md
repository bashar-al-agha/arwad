# FIMIX-PLS validation

One-off check of `aw_assess_fimix_compare()` ([`r/R/fimix.R`](../../r/R/fimix.R)) beyond the unit tests, as
[ADR-0010](../../docs/adr/0010-fimix-pls.md) (decision 7) asks.

- [`validate-seminrExtras.R`](validate-seminrExtras.R) runs `aw_assess_fimix_compare()` and
  `seminrExtras::assess_fimix_compare()` 1.0.4 with their defaults (ten random starts, 5,000 iterations, seed 123)
  for two to five segments on the PLS-SEM Primer's corporate-reputation model and on the ECSI model of
  `seminrExtras`' help page. The objects, the warnings and the random-number state must be identical. The run times
  it prints are informal (one run each), not a benchmark.
- [`validate-seminrExtras.log`](validate-seminrExtras.log) is its output, with the versions used.

Run from the repository root: `Rscript research/fimix/validate-seminrExtras.R`. It needs `seminrExtras`, `seminr` and
an installed `arwad`; it uses `seminrExtras` from `D:/_caches/R-lib/seminrExtras` when that library exists.

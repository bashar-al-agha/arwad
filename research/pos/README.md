# PLS-POS validation

One-off check of `aw_assess_pos_compare()` ([`r/R/pos.R`](../../r/R/pos.R)) beyond the unit tests, as
[ADR-0015](../../docs/adr/0015-pls-pos.md) (decision 7) asks.

- [`validate-seminrExtras.R`](validate-seminrExtras.R) runs `aw_assess_pos_compare()` and
  `seminrExtras::assess_pos_compare()` 1.0.4 with the default search (ten random starts, up to 100 iterations, every
  candidate case, seed 123) on the ECSI model of `seminrExtras`' help pages for two and three segments, and on the
  PLS-SEM Primer's corporate-reputation model for two. The objects (with the `seminr` models of the segments), the
  messages, the warnings and the random-number state must be identical. The run times it prints are informal (one run
  each), not a benchmark.
- [`validate-seminrExtras.log`](validate-seminrExtras.log) is its output, with the versions used.

Run from the repository root: `Rscript research/pos/validate-seminrExtras.R`. It needs `seminrExtras`, `seminr` and an
installed `arwad`; it uses `seminrExtras` from `D:/_caches/R-lib/seminrExtras` when that library exists.

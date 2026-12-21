# CTA-PLS validation

One-off check of `aw_assess_cta()` ([`r/R/cta.R`](../../r/R/cta.R)) beyond the unit tests, as
[ADR-0011](../../docs/adr/0011-cta-pls.md) (decision 7) asks.

- [`validate-seminrExtras.R`](validate-seminrExtras.R) runs `aw_assess_cta()` and `seminrExtras::assess_cta()` 1.0.4
  with their defaults (5,000 bootstrap replicates, seed 123, alpha 0.05, Benjamini-Hochberg, borrowing) on the PLS-SEM
  Primer's corporate-reputation model and on the ECSI model of `seminrExtras`' help page. Both models have only
  composites, so the objects, the messages, the warnings and the random-number state must be identical. The run times
  it prints are informal (one run each), not a benchmark.
- [`validate-seminrExtras.log`](validate-seminrExtras.log) is its output, with the versions used.

Run from the repository root: `Rscript research/cta/validate-seminrExtras.R`. It needs `seminrExtras`, `seminr` and an
installed `arwad`; it uses `seminrExtras` from `D:/_caches/R-lib/seminrExtras` when that library exists.

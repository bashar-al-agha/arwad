# DEA validation

One-off check of `aw_dea()` and `aw_boot_dea()` ([`r/R/dea.R`](../../r/R/dea.R)) beyond the unit tests, as
[ADR-0016](../../docs/adr/0016-dea.md) (decision 7) asks.

- [`validate-dea.R`](validate-dea.R) compares, on simulated data sets:
  1. 24,608 scores with `Benchmarking::dea()` 0.33 and, in part, `deaR::model_basic()` 1.5.4;
  2. the programs on which Arwad and `Benchmarking` differ most, and 236 programs drawn at random, with their exact
     solutions;
  3. the smoothed bootstrap with `Benchmarking::dea.boot()` from the same seed: every replicate score and the
     random-number state;
  4. bias-corrected scores and intervals with `deaR::bootstrap_basic()` on the 19 electricity plants of Simar and
     Wilson (1998). `deaR` draws other random numbers, so these agree up to simulation error only.

  The run times it prints last are informal (one run each, `Benchmarking`'s extrapolated from 100 replicates), not a
  benchmark.
- [`validate-exact.R`](validate-exact.R) compares with exact solutions alone, for what no reference package can
  settle: scores when amounts lie 3 to 18 orders of magnitude apart (each must be right or refused), the largest sum
  of slacks and the multipliers of whole analyses, half of them full of ties, decimal amounts, whose ties their binary
  form breaks, whole numbers with small noise, as computed data carry, and amounts that differ from the third to the
  twelfth digit only.
- [`exact_lp.py`](exact_lp.py) solves a DEA program in exact fractions (Python's `fractions.Fraction`, a two-phase
  simplex method with Bland's rule), so its scores carry no rounding error at all. With `--slacks` it also finds the
  largest sum of slacks at that score.
- [`validate-dea.log`](validate-dea.log) and [`validate-exact.log`](validate-exact.log) are the outputs, with the
  versions used.

Run from the repository root: `Rscript research/dea/validate-dea.R` (about seven minutes; it needs `Benchmarking`,
`deaR`, Python 3 and an installed `arwad`) and `Rscript research/dea/validate-exact.R` (about six minutes; Python 3
and `arwad`).

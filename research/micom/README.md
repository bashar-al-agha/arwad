# MICOM validation

One-off checks of `aw_test_micom()` ([`r/R/micom.R`](../../r/R/micom.R)) beyond the unit tests, as
[ADR-0009](../../docs/adr/0009-micom-and-mga.md) (decision 6) asks.

- [`validate-cSEM.R`](validate-cSEM.R) compares `aw_test_micom()` with `cSEM::testMICOM()` 0.6.1. It uses the
  PLS-SEM Primer's corporate-reputation model (complete cases), once with all composites in Mode A and once with
  one Mode B composite, and runs 2,000 permutations in each package, each package drawing its own. The data are
  standardized and sorted by group, so that both packages compute the same statistics (decision 4a). The observed
  statistics must agree within 1e-10, and the p-values within four standard errors of the difference of two
  independent Monte Carlo estimates, plus 1/R.
- [`validate-cSEM.log`](validate-cSEM.log) is its output, with the versions used.

Run from the repository root: `Rscript research/micom/validate-cSEM.R` (a few minutes; `cSEM`, `seminr` and an
installed `arwad` are needed).

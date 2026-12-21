# Permutation MGA validation

One-off check of `aw_test_mga_perm()` ([`r/R/mga_perm.R`](../../r/R/mga_perm.R)) beyond the unit tests, as
[ADR-0009](../../docs/adr/0009-micom-and-mga.md) (decisions 5 and 6) asks.

- [`validate-cSEM.R`](validate-cSEM.R) compares `aw_test_mga_perm()` with `cSEM::testMGD(.approach_mgd = "Chin")`
  (0.7.1) on the PLS-SEM Primer's corporate-reputation model, complete cases sorted by group, with LIKE as a Mode B
  composite. First it replays `cSEM`'s own 1,000 label permutations (the values its calls of base `sample()`
  return, captured with `trace()`) through Arwad's compiled path. Every permutation difference must agree within
  1e-10, and the p-values must be equal. Then each package runs 2,000 permutations of its own: the observed
  differences must agree within 1e-10, and the p-values within four standard errors of the difference of two Monte
  Carlo estimates, plus 1/R.
- [`validate-cSEM.log`](validate-cSEM.log) is its output, with the versions used.

Run from the repository root: `Rscript research/mga-perm/validate-cSEM.R`. It takes a few minutes and needs `cSEM`,
`seminr` and an installed `arwad`; it uses cSEM 0.7.1 from `D:/_caches/R-lib/cSEM-0.7.1` when that library exists.

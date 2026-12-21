# How much measurement error can a score association withstand?

For a claim about two underlying factors with unknown invalid indicators,
see [the companion latent analysis](latent-results.md). It requires a
congeneric measurement model and provides a different estimand.

For a three-factor linear model, see [direct and indirect association
intervals](path-results.md). The [path derivation](path-design.md) explains
the common invalid-item budget and when a regression becomes unbounded.

This experimental feature checks a joint claim about fixed scores. Its output describes which item omissions and correlated score errors would make the evidence insufficient under stated reliability assumptions. [Statistical model and derivation](design.md) · [R function](../../r/R/measurement.R) · [Tests](../../r/tests/testthat/test-measurement.R).

## Run the simulated example (about one minute)

1. Open **PowerShell** in the Arwad checkout.
2. Change to the repository root. On the development PC, type `Set-Location -LiteralPath 'D:\Arwad\rgoose'`.
3. Run `Rscript --vanilla research/measurement/demo.R`.

✅ The example needs only base R and the checkout. It prints 2, 18 and 74 distinct link and omission scenarios for budgets 0, 1 and 2. At the assumed error bound of 0.25 the two declared associations both clear the target of 0.10 in every scenario. The estimated boundaries are 0.6562, 0.4258 and 0.3519. For budget one, the limiting omission is Z4. For budget two, it is Y2 together with Y4. The script writes no data.

## Read the result

`frontier$supported` refers to the requested absolute error correlation. A positive margin means the smallest lower limit minus its corresponding null maximum is positive. A finite `first_failure` is exclusive. A status of `unsupported_at_zero` means even uncorrelated errors do not suffice. A status of `through_one` means the entire interval passes. Neither case has a numeric tipping point. The `weakest` and `limiting` columns index `scenarios`, where exact omissions and effect directions are retained.

The joint limits cover the displayed budgets for the declared claim. Selecting a different target, key, pair, direction or reliability assumption after viewing the analysis changes that claim. In particular a limiting item is a diagnostic, never proof that the item is defective. A separate content assessment must establish whether shortened scores retain their intended meanings.

## SIMULATED evidence

[Gaussian counts and 95% binomial intervals](results/SIMULATED_gaussian.csv) cover 12 designs with 20,000 independent samples each. Four items per factor load at 0.8 with independent residual SD 0.6. One Y item has either no additional loading or a deliberately large loading of 0.9 on X. The Gaussian sample covariance matrix is drawn directly using the Wishart law. The script checks a reconstruction against the package in each design. With target and error bound both zero, the one-sided central t cutoff is sufficient for every remaining draw.

At n = 350, the percentages of samples supporting a positive relationship were as follows.

| Factor correlation and extra loading | Full score only | All omissions up to one, single budget | Same omissions, joint frontier |
|---|---:|---:|---:|
| 0 and 0 | 5.12% | 2.24% | 1.01% |
| 0 and 0.9 | 99.83% | 5.03% | 2.55% |
| 0.16 and 0 | 83.62% | 73.91% | 62.66% |
| 0.16 and 0.9 | 100.00% | 82.49% | 73.26% |

When the factors are unrelated but one item cross-loads, the full score has a genuine positive population correlation. Its high rejection rate would be misleading **if interpreted as evidence for the intended factor association**. The single-budget intersection-union test uses 0.05. The package protects both displayed budgets with 0.025 each. With a genuine modest signal and clean items, protection costs power. The three rules answer different questions. These rates do not establish superiority over a fitted SEM estimator.

[Bounded counts and 95% binomial intervals](results/SIMULATED_bounded.csv) cover another 8,000 samples. Binary score pairs have marginal success probability 0.35. Each score is copied into two columns to isolate the sampling test. At a target of 0.20 and n = 350, the test supported an effect above target in 2 of 2,000 samples at the boundary and 1,972 of 2,000 at a correlation of 0.50. The marked conservatism can matter in practice. This small design is a check of the implementation and cannot establish calibration for all rating scales.

## REAL questionnaire illustration

The public [psych BFI example](https://cloud.r-project.org/web/packages/psych/refman/psych.html#bfi) supplies 2,800 rows. The scripts keep the same 2,632 complete cases for the ten agreeableness and conscientiousness items, reverse A1, C4 and C5 on the 1–6 scale and retain the supplied row order. Only aggregates are saved. This is an illustration conditional on the observed complete cases. Response-independent ordering, representativeness, and a reliability floor of 0.60 for all reduced scores have not been established.

[Bounded score results](results/REAL_bfi.csv) give first failure at error correlations of 0.3958 with all items, 0.2822 with up to one omission, and 0.2127 with up to two. At the chosen error bound 0.20, omitting A4 and A5 leaves a margin of just 0.0051. The conclusion is sensitive to the external floor. At 0.55 instead of 0.60 the null maximum would be 0.09, above the lower limit of 0.0851. This arithmetic describes a changed assumption, without a new confirmatory claim.

For a common reliability assumption, `floor_above` reports the strict lower threshold for that assumption. Here the two-omission result requires external justification for reliability above 0.5747 for every score. This threshold does not estimate reliability.

[Ordinal comparison](results/REAL_bfi_ordinal.csv) fits a correlated two-factor model to each of the same 56 subsets with [lavaan's ordered WLSMV estimator](https://lavaan.ugent.be/tutorial/cat.html). All 56 models converged and passed its admissibility check with no recorded issues. The full-item score correlation is 0.257 and the factor correlation is 0.371. After removing A4 and A5 they are 0.183 and 0.309. The model imposes a factor structure on ordered responses. Its correlation estimate does not validate the score reliability assumption or calibrate the proposed limits. All model rows, including residual diagnostics, are retained.

## Reproduce the evidence (about 5–10 minutes)

In **PowerShell** at the repository root, use an R library that already contains `psych` and `lavaan`. The recorded run used R 4.6.1, psych 2.6.9 and lavaan 0.7.3 on Windows.

1. Create a fresh output directory with `New-Item -ItemType Directory -Path ..\_verify\measurement-replay\lib -Force`.
2. Install this checkout in the temporary library with `R.exe CMD INSTALL --library=../_verify/measurement-replay/lib r`.
3. Point this window to the temporary library with `$env:R_LIBS = (Resolve-Path ..\_verify\measurement-replay\lib).Path`.
4. Run `Rscript --vanilla research/measurement/validate.R ../_verify/measurement-replay`.
5. Run `Rscript --vanilla research/measurement/ordinal.R ../_verify/measurement-replay`.

✅ Expect 36 Gaussian result rows, 4 binary rows, 3 questionnaire budgets and 56 ordinal models. The four CSV files are written to `..\_verify\measurement-replay`. The simulation seeds are 61703 and 61704. The demo uses 61705. Reference CSVs are under `research/measurement/results`.

## Troubleshooting (about one minute)

1. If the function is missing, run `Rscript --vanilla -e "print(find.package('arwad'))"`. ✅ The directory should end in `measurement-replay/lib/arwad`.
2. If the comparison fails to start, run `Rscript --vanilla -e "print(sapply(c('psych','lavaan'),requireNamespace,quietly=TRUE))"`. ✅ Both entries should be `TRUE`. The demo runs without either package.
3. If a score becomes constant or a Gaussian pair becomes nearly perfectly correlated, inspect the keyed items for that pair. Stop interpretation until the design is resolved. Removing a failed subset changes the claim.

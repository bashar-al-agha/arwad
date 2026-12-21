# Direct and indirect associations that survive invalid items

`aw_path_robustness()` reports simultaneous outer intervals for the standardized first, mediator, direct, indirect and total associations of a three-factor model X → M → Y, when some indicators may be invalid and item errors may correlate up to a stated limit. A sign is reported only when the whole interval excludes zero; otherwise the result is unresolved, or indeterminate when no proposed set of invalid items is compatible with the data. These are associational quantities; no causal conclusion follows from them.

[Mathematical specification](path-design.md) · [Implementation](../../r/R/path-robustness.R) · [Package tests](../../r/tests/testthat/test-path-robustness.R)

## Independent checks

[`check-path.R`](check-path.R) tests the geometry and optimization of the installed package against independent computations (run 21 December 2026):

- **Extrema.** On 200 random correlation rectangles, the analytic endpoints of the mediator, direct and indirect coefficients equal a numerical optimization of the projection itself (`solve()` at each corner, `optimize()` over the XM correlation) to 7.1e-15.
- **Compatibility.** On 500 random triples, the attainable correlation triples at 3,000 endpoints keep a correlation matrix positive semidefinite (smallest determinant -2.0e-11, rounding).
- **Exact recovery.** On 120 signed population examples, intervals computed from exact pair moments have width at most 2.0e-12.

## SIMULATED calibration

[`calibrate-path.R`](calibrate-path.R) draws 100 samples of 1,000 cases for each design (three indicators per factor with loadings 0.87, 0.90 and 0.92; first coefficient 0.5, direct 0.2; mediator coefficient -0.3, 0 or 0.3), with and without one contaminated indicator, and evaluates each sample with budgets of zero and one invalid item ([results](results/SIMULATED_path_calibration.csv), [draws](results/SIMULATED_path_draws.csv)). Rates are out of 100.

| Design | Budget | Budget covers the design | Joint coverage | Correct sign | Wrong sign | Unresolved | Indeterminate |
|---|---:|---|---:|---:|---:|---:|---:|
| Positive, clean | 0 | yes | 100 | 100 | 0 | 0 | 0 |
| Positive, contaminated | 0 | no | 97 | 100 | 0 | 0 | 0 |
| Positive, contaminated | 1 | yes | 100 | 100 | 0 | 0 | 0 |
| Null, clean | 0 | yes | 100 | 0 | 0 | 100 | 0 |
| Null, contaminated | 0 | no | 0 | 0 | 0 | 0 | 100 |
| Null, contaminated | 1 | yes | 100 | 0 | 0 | 100 | 0 |
| Negative, contaminated | 0 | no | 44 | 49 | 0 | 0 | 51 |
| Negative, contaminated | 1 | yes | 100 | 100 | 0 | 0 | 0 |

Joint coverage was complete whenever the budget covered the contamination. No sample produced a wrong sign (upper 95% limit 3.6% per design). Where the budget was too small, the method withheld judgment (indeterminate) rather than reporting a wrong direction, but coverage fell (44% and 0% in two designs): the guarantee needs the budget to include the actual number of invalid items.

## Limitations

- Coverage is conditional on the specified congeneric model, the invalid-item budget and the residual correlation limit; the intervals do not detect which items are invalid.
- The rectangular relaxation of the correlation intervals can include infeasible triples, so intervals can be conservative. Adjusted quantities become unbounded when the XM interval reaches a singular regression.
- Bounded (rating-scale) inference is valid but wide for small samples; the package tests include an informative case (3,000 rows on a 1-7 scale) and an uninformative one.
- Omitted structural confounders are outside the analysis. Independent methods review and calibration under other data designs remain open.

# What can the items establish about a factor correlation?

`aw_latent_robustness()` reports a one-sided lower confidence bound under a specified two-factor model. A researcher can ask whether a correlation exceeds 0.30 when any one item may measure the wrong construct. The output shows the least favorable exclusion and the item pairs that support the bound. It requires no external reliability estimate. It does require positive loadings on the designated factors, errors orthogonal to both factors, a defensible allowance for residual dependence and a credible maximum number of invalid items.

[Mathematical specification](latent-design.md) · [Implementation](../../r/R/latent.R) · [Package tests](../../r/tests/testthat/test-latent.R)

## What the comparison measures

[HTMT2](https://research.utwente.nl/en/publications/htmt2-an-improved-criterion-for-assessing-discriminant-validity-i/) already uses geometric means to cancel unequal loadings. [SEMsens](https://pmc.ncbi.nlm.nih.gov/articles/PMC8908408/) already investigates sensitivity to model misspecification. The candidate contribution here is a joint lower bound combining three elements.

- Each directed cross-item lower limit and within-block upper limit constrains the same underlying factor correlation.
- A graph calculation finds the strongest bound from those inequalities, even if some individual cross-item limits are uninformative. The sequence of ratios is available for inspection.
- Taking the weakest compatible result over every possible invalid set protects against unknown item identities. A budget counts items, not respondents. The protection applies only if the true number of invalid items does not exceed the budget and the other assumptions hold.

The experiments compare the graph with two restricted uses of **the same pair limits**. One uses only the strongest cross-item limit. The other takes the geometric mean over all positive cross limits and divides by the square root of the product of the within-block geometric means. This second comparator returns an uninformative bound if any cross limit is nonpositive. It is a diagnostic constructed for this experiment, distinct from a published HTMT2 point estimate or bootstrap interval. Neither comparator establishes superiority over fitted SEM procedures. The graph contains the direct constraints and permits all the geometric cancellations, so improvement over these restricted comparators is expected by construction. The empirical question is how often that difference matters.

## SIMULATED evidence

[Seeded examples](results/SIMULATED_latent.csv) use 1,200 rows and eight unequal loadings. With a true factor correlation of 0.65, no residual dependence and up to one invalid item, the graph yields a lower bound of 0.4224. The direct bound is 0.2378. The all-pairs geometric calculation cannot certify a positive result. When Y4 is replaced by a measure of X, the graph bound assuming every item valid rises to 0.7945, above the truth. Allowing one unknown invalid item reduces it to 0.4509. Excluding Y4 gives that limiting result. The design deliberately makes contamination strong.

[Calibration](results/SIMULATED_latent_calibration.csv) includes six Gaussian designs with 2,000 independent samples of 1,200 cases per design. Each generated sample is evaluated at budgets zero and one. Rates in the table are the fraction whose bound exceeded **the true directed factor correlation**, including indeterminate outcomes in the denominator. No indeterminate outcomes occurred.

| True correlation | Data generation | Assumed residual limit | No invalid items allowed | One invalid item allowed |
|---:|---|---:|---:|---:|
| 0.30 | Clean indicators | 0 | 0% | 0% |
| 0.30 | Y4 measures X | 0 | 100% | 0.05% |
| 0.65 | Clean indicators | 0 | 0% | 0% |
| 0.65 | Y4 measures X | 0 | 100% | 0% |
| 0 | Shared errors at 0.30 | 0 | 100% | 100% |
| 0 | Shared errors at 0.30 | 0.30 | 0% | 0% |

The single overstatement in 2,000 trials has an exact 95% binomial interval of 0.0013% to 0.2783%. A zero count still has an upper endpoint of about 0.184%. The low rates in covered settings indicate conservatism. The 100% failures occur where the assumed model excludes the data-generating process. Allowing one invalid item cannot repair shared dependence across all items.

In the clean 0.65 condition with one invalid item allowed, the graph cleared a 0.30 target in 2,000 of 2,000 samples. Using just the direct bound cleared it in 13 of 2,000. The sample is large and the signal strong. Smaller samples, weaker effects, alternative patterns of dependence, missing responses and independent replication remain open.

The [calibration script](calibrate-latent.R) draws Gaussian sufficient statistics using the Wishart distribution. It rounds each signed sample correlation down to a grid with spacing 0.001 before computing the limit. This makes limits weakly more conservative than full precision. For speed it evaluates two graph steps at a time, cross-checking the first two draws of all nine candidate sets in each of the six designs against the installed solver. The CSV flags assumptions that exclude the actual data generation. The script uses a fixed seed.

## REAL questionnaire illustration

The [BFI example](results/REAL_latent.csv) uses the same 2,632 complete responses and item keys as the [score analysis](README.md). The bounded method treats the six categories as numeric scores. The ordinal CFA in that analysis estimates a different quantity under different assumptions.

| Absolute residual correlation allowed | Zero invalid | Up to one invalid | Up to two invalid |
|---:|---:|---:|---:|
| 0 | 0.2093 | 0.1269 | 0.0648 |
| 0.02 | 0.0566 | Uninformative | Uninformative |
| 0.05 | 0.0018 | Uninformative | Uninformative |

Entries are lower bounds. The prespecified illustration threshold is 0.10. With independent errors the one-item result clears it. Allowing residual correlation as small as 0.02 removes that evidence. Uninformative means the procedure reports the trivial lower bound of -1. It does not estimate a correlation of -1. The conservative scaling and simultaneous coverage of 45 item pairs reduce power. This example is exploratory. The data alone do not justify zero residual correlation, the congeneric structure or the contamination budget.

## Independent numerical checks

[Reference checks](check-latent.R) formulate the log inequalities separately in `lpSolve`. Across 300 fixed-seed cases the graph and the LP agreed on feasibility. The largest absolute numeric gap was about 1.01e-12, including a deliberate 1e-12 downward adjustment. There were 186 informative cases, 26 uninformative cases and 88 contradictions. The longest reconstructed witness had 12 transitions. For 16 bounded cases the compressed calculation agreed with explicit enumeration of every maximum matching to within 1e-12. These are checks of distinct numerical formulations, separate from the package's bit-identical compiler tests. Independent authorship, external statistical review and prior-art assessment remain outstanding.

A near-zero Gaussian tail in the Y4 example caused quadrature over beta quantiles to fail. The implementation now integrates the beta density directly on both sides of its mean. [Independent SciPy integration](check-tail.py) of the noncentral t mixture gave 2.978403374700187e-11, compared with 2.978403366332779e-11 from the new R implementation.

## Reproduce the checks (about 2–5 minutes)

Use **PowerShell** at the repository root. The scripts need this checkout installed. The recorded environment used R 4.6.1, lpSolve 5.6.23 and psych 2.6.9. Only the independent tail reference requires Python and SciPy.

1. Create an isolated library with `New-Item -ItemType Directory -Path ..\_verify\latent-replay\lib -Force`.
2. Install this tree with `R.exe CMD INSTALL --library=../_verify/latent-replay/lib r`.
3. Select that library with `$env:R_LIBS = (Resolve-Path ..\_verify\latent-replay\lib).Path`.
4. Run `Rscript --vanilla research/measurement/check-latent.R`.
5. Run `Rscript --vanilla research/measurement/latent-examples.R ../_verify/latent-replay`.
6. Run `Rscript --vanilla research/measurement/calibrate-latent.R ../_verify/latent-replay`.
7. Run `python research/measurement/check-tail.py`.

✅ Expect 300 LP comparisons, 16 matching checks, and 8, 9 and 12 rows in the simulated examples, real examples and calibration CSVs respectively. Output stays in `..\_verify\latent-replay`.

## Troubleshooting (about one minute)

1. If the function is missing, run `Rscript --vanilla -e "print(find.package('arwad'))"`. ✅ The path should end in `latent-replay/lib/arwad`.
2. If a reference check cannot start, run `Rscript --vanilla -e "print(sapply(c('lpSolve','psych'),requireNamespace,quietly=TRUE))"`. ✅ Both entries should be `TRUE`.
3. If all candidates conflict, inspect the item coding and model assumptions. Do not interpret an indeterminate result as support or select an exclusion after seeing the outcome.

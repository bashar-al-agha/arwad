# ADR-0018: Panel models with few units

**Status:** Accepted, 23 December 2026 · **Function:** `aw_panel_wild()` in [`r/R/panel_wild.R`](../../r/R/panel_wild.R) · **Tests:** [`test-panel-wild.R`](../../r/tests/testthat/test-panel-wild.R)

## Context

Clustered standard errors are right when there are many units. Many studies have 10 hospitals, 15 firms or 20 countries. In our simulations with 5 to 20 units over 8 years ([`few-units.R`](../../research/panel/few-units.R), [log](../../research/panel/few-units.log); 2,000 panels per case), the clustered test at the 5% level found an effect that was not there in 7% to 10% of the panels, and in 44% when a reform took place in one of twelve units.

The bootstrap over units ([ADR-0017](0017-panel-models.md)) does not solve this: with few units, draws without the units that matter are frequent. The literature recommends the wild cluster bootstrap with the null hypothesis imposed, and the cluster jackknife (Cameron, Gelbach and Miller, 2008; MacKinnon, Nielsen and Webb, 2023a, 2023b). In R, `fwildclusterboot` and `summclust` did this; CRAN archived them on 29 May 2024 and 2 November 2025.

## Decision

1. **One call, the whole checklist.** MacKinnon, Nielsen and Webb (2023a) ask studies with clustered data to report the number and sizes of the clusters, their leverage, the effective number of clusters, the estimates without each cluster, jackknife standard errors and a wild cluster bootstrap. `aw_panel_wild(x)` returns all of it for every regressor of a model of `aw_panel()`.
2. **The method that its authors recommend.** "If we had to recommend just one method, it would be the WCR-S bootstrap" (2023b). `"WCR-S"` is therefore the default and `"WCR-C"`, the classic version, the alternative. Weights are Webb's six points with fewer than 12 clusters and signs otherwise.
3. **The interval inverts the test.** Under the hypothesis that the coefficient is `estimate - d`, the numerator of every draw's t value is linear in `d` and the square of its standard error quadratic. One set of draws thus gives the p-value of every hypothesis, and the limits are found by bisection. The test rejects when the p-value is at most 5%, and the interval holds every hypothesis with a larger one. `fwildclusterboot` 0.13.0 has WCR-S for the hypothesis 0 only, without an interval.
4. **Random effects and two-way effects.** Weights that are the same for all rows of a unit pass through deviations from the unit's mean and through quasi-demeaning, so that the bootstrap works on the transformed regression. They do not pass through deviations from the periods' means; period effects therefore enter as dummy variables. Period means leave the regressors and the response before that, so that a regressor with large common movements loses no digits. The variance components of random effects count as known.
5. **The sample counts as one of the draws.** The p-value is `(1 + larger) / (1 + draws)`, also when all patterns of weights are used, so it is never 0. `fwildclusterboot` compares with `>` and can report 0. Draws whose absolute t value equals the sample's within a relative 1e-9 count as larger, because rounding would otherwise decide.
6. **Period effects count in the correction for few clusters,** whether they come from `effect = "twoways"` or from `factor(year)`. The table is then the same for both ways to write the model. `aw_panel_vcov()` follows `plm` there and does not count them.
7. **The output says when no test can be trusted.** When a coefficient has no estimate without one of the clusters, or when fewer than 4 clusters count, a sentence says what goes wrong. The simulations show why: with a reform in 1 of 12, 2 of 12 and 2 of 30 units (1.2, 2.9 and 2.3 clusters that count) the clustered test found an effect that was not there in 44%, 15% and 22% of the panels, while the bootstrap found one that was there in only 0.4%, 6% and 0.8%. From 3 of 12 and 4 of 30 units on (5 clusters that count) the bootstrap's rate was 5%, and it found real effects about as often as the jackknife.
8. **A variable that concerns one cluster only.** WCR-S needs the restricted fit without each cluster. When a variable belongs to a single cluster (a dummy variable for one hospital's strike, or a year in which only one unit was observed), that fit leaves a direction open. Every solution then gives the same test, because the open direction is orthogonal to the tested coefficient and has no part in the other clusters; Arwad takes the smallest solution. Clusters may cross units in models without unit effects, for example the years in a model with period effects only.

## Equivalence

- Every draw refitted from its definition with `lm()`, for all models, two kinds of clusters, both types and several hypotheses: t values within 3e-13, p-values identical (gate 1e-9).
- `fwildclusterboot` 0.13.0 with all 512 sign patterns: the same number of patterns above the sample's t value for 24 hypotheses.
- Jackknife, leverage and effective clusters: leave-one-out fits, and `summclust` 0.7.2 within 1e-13.

## Clean-room record

Sources: the papers cited in the help page, the help pages of `fwildclusterboot` and `summclust`, and their output. Their source code was not read.

## Consequences

- Studies with few units get a p-value and an interval that hold, or a clear statement that nothing does.
- The same draws can serve several models of one study at once, which the check over models in [ADR-0019](0019-panel-robustness.md) uses.

# ADR-0019: Does a panel conclusion hold in every defensible model

**Status:** Accepted, 23 December 2026 · **Function:** `aw_panel_robustness()` in [`r/R/panel_robustness.R`](../../r/R/panel_robustness.R) · **Tests:** [`test-panel-robustness.R`](../../r/tests/testthat/test-panel-robustness.R)

## Context

A paper reports one model. Its conclusion can depend on choices that others would have made differently: a control variable, year effects, fixed or random effects. Whoever tries several models and reports the best one finds effects that are not there, often without noticing. In our simulations ([`choice.R`](../../research/panel/choice.R), [log](../../research/panel/choice.log)) the best of 32 models was significant at the 5% level in 24% to 28% of the panels without any effect, the planned model in 5% to 6%.

Specification curves (Simonsohn, Simmons and Nelson, 2020) show the results of all models side by side; `specr` and `speccurvieR` draw them in R. With few units, such a picture needs the inference of [ADR-0018](0018-few-units.md), and the search among models needs a correction that knows how strongly the models' results are related. `wildrwolf` had such a correction (Romano and Wolf, 2005) with the wild cluster bootstrap; CRAN archived it on 29 May 2024. We found no package that puts the three together for panel models.

Arwad already asks "does the conclusion hold?" of survey studies ([four checks](https://arwad.dev/articles/conclusion-checks.html)). This is the same question for panel models.

## Decision

1. **The user names the models, for substantive reasons.** `optional` lists the terms that reasonable researchers might leave out, and every combination is estimated on the same rows; `also` adds other models. A model that occurs twice counts once, and there can be 256 at most. The function does not search for models. The help page and the guide say to choose them before looking at the results, and that a variable which the regressor itself influences belongs in none of them.
2. **An interval over all models.** It goes from the smallest lower to the largest upper limit. If any one of the models is right, its own interval contains the true value with the stated probability, and the interval over all of them does so at least as often, without anyone knowing which model is right. When none is right, no interval helps, and the output does not claim otherwise ("If one model is right").
3. **The verdict is one sentence.** The conclusion *holds* when that interval does not contain the hypothesis, which means that every model gives the same direction and an interval without it. When all estimates have the same direction, but some intervals contain the hypothesis, the evidence is "not strong in all of them". The conclusion *depends on the model* when others point the other way. When the main model's own interval contains the hypothesis, it "leaves the direction open". When the conclusion depends on the model, the output names the choice that separates the models most, for example "patients: 4 of 4 models with it agree, 0 of 4 without".
4. **A p-value for the best of the models.** All models get the same weights of the clusters in each draw, so the relation between their results is kept. For each draw and model, the p-value the draw would have had is computed; the smallest one over the models gives the step-down adjustment (Westfall and Young, 1993; Romano and Wolf, 2005). P-values rather than t values are compared, because the t values of models with different clusters have different distributions. The adjusted value answers for a model chosen after seeing all; for a model fixed in advance the unadjusted one is right, and both are shown. Every model has a most extreme draw of its own, so with *n* models the smallest possible adjusted value is up to *n* divided by the number of draws. There are therefore at least 100 draws for each model unless the user asks for fewer, and then the output says so.
5. **Units and periods.** The estimates without each unit and without each period are refits of the main model. `turn` leaves out one unit after the other, always the one without which the estimate comes closest to the hypothesis, until the sign changes or half of the units are gone. A variable that concerns only a unit left out, such as its own dummy variable, leaves with it. The set it finds is confirmed by a refit. It is not always the smallest one, and the output does not say so. Giordano, Meager and Broderick (2026) ask the same of single observations and approximate the answer; in a panel the units are what a study samples, and few enough for exact fits.
6. **A figure for the paper.** `plot()` draws the specification curve in black and grey: the estimates with their intervals, the main model in black, and below them what each model contains.

## Simulation

8 years, errors related over time, 1,000 panels per case ([log](../../research/panel/choice.log)).

| Units | No effect: main model | best of 32 models | best, adjusted | Effect 0.3, interval contains it: main model | a wrong model | over all 8 models |
| --: | --: | --: | --: | --: | --: | --: |
| 12 | 6.4% | 28.2% | 6.0% | 93.5% | 77.6% | 99.6% |
| 20 | 5.1% | 24.8% | 5.0% | 94.8% | 61.2% | 98.9% |
| 40 | 5.4% | 24.5% | 4.6% | 94.9% | 33.4% | 99.1% |

The first three columns give the share of panels that are significant at the 5% level; the simulation error of 5% is 0.7 points. In the second part, half of the 8 models leave out a variable that matters. The interval of such a model misses the true value more often the more units there are, because it closes in on a wrong number. The interval over all models contains it in about 99% of the panels, without anyone knowing which models are right; its price is its width.

## Equivalence

- Every row equals `aw_panel_wild()` for that model on its own with the same draws: fixed, random, two-way, time, between and pooled models, also with other rows than the main model, with units and with larger clusters as the clusters (within 1e-9).
- The adjusted p-values equal those of a version written out from the definition, model by model and draw by draw, also when one model lacks a unit. Draws whose t values differ only by rounding count as equal, so that the result is the same on every platform.
- The estimates without a unit, without a period and without the units that carry the sign equal `aw_panel()` on the reduced data.

## Clean-room record

Sources: the papers cited here and in the help page, and the CRAN pages and manuals of `specr`, `speccurvieR` and `wildrwolf`. Their source code was not read.

## Consequences

- One call answers what reviewers ask about a panel result: other models, the choice among them, single units, single years.
- The step-down needs only the draws of several models with the same weights, so the same check can follow for regression and for PLS-SEM paths.

## References

- Giordano, R., Meager, R., & Broderick, T. (2026). An automatic finite-sample robustness metric: When can dropping a little data change conclusions? Part I: Definitions and experiments. *Philosophical Transactions of the Royal Society A*, 384(2321), 20250001.
- Romano, J. P., & Wolf, M. (2005). Exact and approximate stepdown methods for multiple hypothesis testing. *Journal of the American Statistical Association*, 100(469), 94-108.
- Simonsohn, U., Simmons, J. P., & Nelson, L. D. (2020). Specification curve analysis. *Nature Human Behaviour*, 4(11), 1208-1214.
- Westfall, P. H., & Young, S. S. (1993). *Resampling-based multiple testing: Examples and methods for p-value adjustment*. Wiley.

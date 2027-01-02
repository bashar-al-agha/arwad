# ADR-0027: Both models of a comparison from the same folds

**Status:** Accepted, 2 January 2027 (delegated by the project lead) · **Specification:** [`spec/methods/cvpat-pair`](../../spec/methods/cvpat-pair/), version 2 · **Experiments:** [`research/cvpat`](../../research/cvpat/)

## Context

CVPAT compares two PLS-SEM models by the errors with which they predict cases that they have not seen. It splits the cases into folds and predicts each case from a model estimated without its fold. [ADR-0026](0026-checked-cvpat.md) makes sure that row *i* of both models is the same case, and left one question open: are both models also estimated from the same training cases?

In `seminrExtras` 1.0.4, and so in Arwad's copy of it, they are not. The second model gets folds of its own. Liengaard et al. (2021) describe one split and a paired test. The difference shows best where there is nothing to find, when a model is compared with itself:

| Cases | Repetitions | Surveys | Separate folds: p < 0.05 | Separate folds: variance of t | Same folds: difference |
|---:|---:|---:|---:|---:|---:|
| 50 | 1 | 2,000 | 17.4% | 2.13 | always 0 |
| 100 | 1 | 2,000 | 18.9% | 2.28 | always 0 |
| 250 | 1 | 2,000 | 19.1% | 2.26 | always 0 |
| 500 | 1 | 2,000 | 19.4% | 2.31 | always 0 |
| 100 | 10 | 400 | 17.8% | 2.02 | always 0 |
| 250 | 10 | 400 | 17.5% | 2.16 | always 0 |

So p < 0.05 comes up in 17 to 19 of 100 comparisons, with 50 as with 500 cases. More repetitions do not help: they make the difference smaller, and its standard error too. The specification explains why and gives a formula.

## Decision

1. `aw_assess_cvpat_compare()` gets the argument `same_folds`. With `TRUE` both models predict each case from the same training cases, in every repetition. A model compared with itself then has a difference of exactly 0.
2. **The default stays `FALSE`,** because the function promises the numbers of `seminrExtras`, bit for bit. Where folds are drawn and the argument is not given, a message says once in a session what the function does and how to change it ([ADR-0025](0025-specification.md): a difference is never hidden).
3. `same_folds = TRUE` stops when the targets or their measurement modes differ, or when an indicator that both models use has another value in the same row. Only `case_ids` can show that the rows are the same cases: two cases with the same answers can change places.
4. **Where both models predict a target identically there is no test.** That happens when only the order of the constructs differs, or when a change of the model does not reach the target. What differs then is rounding, and a test of rounding gives any p-value: 0.027 in one example with answers multiplied by 1,000. Two predictions count as identical if the error of no case and no indicator differs by more than 1e-9 of the indicator's standard deviation ([ADR-0004](0004-numerical-equivalence-gate.md)). So the unit of measurement does not matter, and an income in rupees cannot hide a difference in a rating from 1 to 5.
5. Three laws describe it, PAIR-4 to PAIR-6. The tests compare the losses with `seminr`'s own predictions after the same seed.

## What it changes for two different models

Simulated surveys, 10 folds. *Better* and *worse* say how often the second model is significantly better or worse than the first at p < 0.05. *Other seed* says how often a second seed changes the conclusion for the same survey.

| Second model | Cases | Repetitions | Surveys | Separate folds: better | worse | other seed | Same folds: better | worse | other seed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| one useless path more | 100 | 1 | 1,000 | 2.3% | 14.1% | 25.7% | 0.0% | 18.5% | 16.8% |
| one useless path more | 250 | 1 | 1,000 | 2.4% | 13.2% | 25.9% | 0.0% | 20.0% | 16.1% |
| one useful path more | 100 | 1 | 1,000 | 5.3% | 2.0% | 10.7% | 2.7% | 1.3% | 3.0% |
| one useful path more | 250 | 1 | 1,000 | 25.2% | 0.3% | 21.5% | 22.2% | 0.0% | 9.3% |
| an equal rival | 100 | 1 | 1,000 | 2.1% | 2.2% | 3.2% | 2.9% | 2.0% | 1.7% |
| an equal rival | 250 | 1 | 1,000 | 2.1% | 3.2% | 3.5% | 2.1% | 3.3% | 1.0% |
| one useless path more | 100 | 10 | 200 | 0.0% | 26.0% | 20.5% | 0.0% | 32.5% | 7.5% |
| one useless path more | 250 | 10 | 200 | 0.0% | 19.5% | 20.0% | 0.0% | 34.0% | 8.0% |
| one useful path more | 100 | 10 | 200 | 3.5% | 1.0% | 1.5% | 4.0% | 2.0% | 1.0% |
| one useful path more | 250 | 10 | 200 | 25.0% | 0.0% | 8.5% | 21.0% | 0.0% | 1.5% |
| an equal rival | 100 | 10 | 200 | 2.5% | 0.0% | 1.5% | 3.5% | 0.5% | 1.0% |
| an equal rival | 250 | 10 | 200 | 1.0% | 1.0% | 1.0% | 1.0% | 1.0% | 1.5% |

- **The two rivals: no more false findings with separate folds.** They are equally good in truth and differ significantly in 2 to 5% of the surveys, with separate and with the same folds.
- **With the same folds the conclusion depends less on the seed.** With one repetition a second seed changed it in 3 to 26% of the surveys with separate folds and in 1 to 17% with the same folds; with 10 repetitions in 1 to 20.5% against 1 to 8%.
- **A useless path is no longer taken for an improvement.** With one repetition and separate folds it was called significantly better in 47 of 2,000 surveys, with the same folds in none. With 10 repetitions that did not happen either way.
- **Separate folds find a real improvement a little more often,** but part of that is luck: with 250 cases and one repetition they found the useful path in 25.2% instead of 22.2% of the surveys, and a second seed changed 21.5% instead of 9.3% of the conclusions.

## Consequences

- New studies should use `same_folds = TRUE`; the help page and the [guide](https://arwad.dev/articles/pls-sem.html) say so. A result of `seminrExtras` can still be reproduced exactly.
- Models that `seminrExtras` handles for Arwad (consistent PLS, interaction terms) are predicted with `seminr::predict_pls()` when `same_folds = TRUE`, because `seminrExtras` has no such option.
- With leave-one-out (`noFolds = NULL`) both models have the same training cases anyway. There the argument changes the random numbers of the bootstrap and, by rounding, last digits.

## Review

A second reviewer derived the formula without reading ours and came to the same result. The review also found that the check without `case_ids` had been too weak, and that the limit for "no difference" depended on the unit of measurement. Both are repaired and have tests.

# Generalised linear models

**Version 1**, 2 January 2027 · **In R:** `aw_glm_fit()`, `aw_boot_glm()`, `aw_glm_check()`

## The question

How does a yes-or-no outcome, a count or a measurement depend on several predictors at once? The three answers are logistic, Poisson and linear regression.

## What goes in

- `y`, the outcome of `n` cases, and `X`, a matrix with one row for each case and one column for each of `p` predictors. The first column is usually the constant 1.
- `w`, positive weights: for shares, the number of trials behind each share. Without weights all are 1.
- The family, which says what kind of number `y` is:

| Family | y | Mean μ of a case with η = xβ | Variance v(μ) | Range of μ | Deviance d(y, μ) of one case |
|---|---|---|---|---|---|
| Binomial, logit link | a share between 0 and 1 | 1 / (1 + exp(−η)) | μ(1 − μ) | 0 < μ < 1 | 2 [y ln(y/μ) + (1 − y) ln((1 − y)/(1 − μ))] |
| Poisson, log link | 0, 1, 2, … | exp(η) | μ | μ > 0 | 2 [y ln(y/μ) − (y − μ)] |
| Gaussian, identity link | any number | η | 1 | any | (y − μ)² |

A term with y = 0 or 1 − y = 0 in front of the logarithm is 0.

## The definition

The estimates are the coefficients β for which the deviance D(β) = Σ wᵢ d(yᵢ, μᵢ) is smallest, which are those for which the data are most likely.

**They exist, and there is only one such β, exactly if** the columns of X are independent of each other and there are means m strictly inside their range with the same totals as the data, X′Wm = X′Wy (Barndorff-Nielsen, 1978; for logistic regression Albert & Anderson, 1984). At the estimates, the fitted means themselves are such means: X′W(y − μ) = 0.

If there are no such means, the outcome of some cases can be told with certainty from their predictors. Then the likelihood keeps growing while at least one coefficient grows or falls without end, and every program that reports a number for it reports only where it stopped. A coefficient has a finite estimate all the same if the other cases determine it. The estimate of the rest is ∞ or −∞, or, where both ways are open, there is none at all.

**Whether finite estimates exist can be proved from the data.** Call a case *full* if its outcome is at the upper end of its range (every trial a yes) and *empty* if it is at the lower end (every trial a no, a count of zero). Exactly one of these two things exists:

- a number mᵢ for each case, positive for full and negative for empty cases, with X′m = 0. It proves that finite estimates exist: along every direction some case loses.
- a direction d with xᵢd ≥ 0 for every full, xᵢd ≤ 0 for every empty and xᵢd = 0 for every other case, but not 0 for all. It proves that none exist: along d no case loses and at least one gains. The cases with xᵢd ≠ 0 are those that can be told.

This is the same for the links probit, cauchit and complementary log-log, for negative binomial models with the log link, and for the quasi versions, because there too the probability of a case goes to 0 at one end and to 1 at the other.

**The covariance matrix** of the estimates is φ (X′WVX)⁻¹ with V = diag v(μᵢ). φ is 1, and D/(n − p) for the Gaussian family.

**Where a coefficient has no finite estimate,** a standard error means nothing, but the data still say something. The likelihood ratio of a value b is LR(b) = D(b) − D, where D(b) is the smallest deviance with this coefficient fixed at b and D the deviance that the model approaches. The p-value of b is the probability of a likelihood ratio at least as large as that of the data if the coefficient is b and the others have the estimates that belong to it. It is counted over all possible outcomes where there are no more than 20,000, and otherwise over data sets drawn from that model. The p-value for zero and the finite end of the interval of all values with a p-value above 1 − level belong to the result.

**The smallest deviance D(b) can be proved as well.** The linear predictor is η = o + Xβ, where o is its given part. Whatever β is, D(b) is not above the deviance of this η, because that one can be reached. And D(b) is not below 2 Σ wᵢ [h(mᵢ) + (mᵢ − yᵢ) oᵢ − h(yᵢ)] for any means m with the totals of the data, X′Wm = X′Wy, where h(m) is −m ln m − (1 − m) ln(1 − m) for a share and m − m ln m for a count. Cases that can be told may be left out of this sum. The closer η is to the estimates, the closer are the two bounds.

**Distances are measured in standard errors.** For a difference δ of two sets of coefficients, ‖δ‖ = √(δ′ X′WVX δ / φ). No coefficient differs by more than ‖δ‖ times its own standard error, and no prediction by more than ‖δ‖ times its own.

## The laws

| Law | Statement | Tolerance |
|---|---|---|
| GLM-1 | **The maximum.** The estimates are the maximum of the likelihood: the next step towards it, (X′WVX)⁻¹X′W(y − μ), is as good as zero. | ‖step‖ ≤ 0.00001 |
| GLM-2 | **The deviance.** The reported deviance is the one of the reported coefficients. | 1e-9 |
| GLM-3 | **Existence.** Where no finite estimate exists, the result of `aw_glm_check()` says so and for which coefficients. Where finite estimates exist, it says that. Either way the proof is part of the result. | none; sums that are zero in the proof: 1e-9 of what was added up |
| GLM-4 | **Units.** Another unit or another zero of a predictor changes its coefficient and the constant accordingly, and no fitted mean and no deviance. | ‖difference‖ ≤ 0.00001, deviance 1e-9 |
| GLM-5 | **Order.** The order of the cases does not matter. | ‖difference‖ ≤ 0.00001, deviance 1e-9 |
| GLM-6 | **Weights.** A case with the weight k counts as much as k equal cases, and a share out of k trials as much as k answers of yes or no. | ‖difference‖ ≤ 0.00001 |
| GLM-7 | **Mirror.** Exchanging yes and no changes only the signs of the coefficients; so does changing the sign of a measurement. | ‖difference‖ ≤ 0.00001, deviance 1e-9 |
| GLM-8 | **Nesting.** Leaving out a predictor never lowers the deviance. | 1e-9 |
| GLM-9 | **Redundancy.** A predictor that is a combination of the others gets no coefficient of its own, and the deviance stays the same. | 1e-9 |
| GLM-10 | **The test without an estimate.** For a coefficient without a finite estimate, p and the limit are those of the definition above, zero lies in the interval exactly if its p-value is above 1 − level, and each D(b) behind them lies between its two bounds. | D(b): 1e-9; p: 0.000001 where outcomes are counted, otherwise the error of the drawn data sets; the limit: 0.2% of itself or of the coefficient's unit |

The tolerance of a deviance is relative to its size plus one. The unit of a coefficient is 1 divided by the largest difference of its predictor from the mean.

## The five principles

1. **Compatibility.** `aw_glm_fit()` returns what `stats::glm.fit()` returns, bit for bit. What it does not cover runs in `glm.fit()` itself.
2. **Performance.** The bootstrap of a logistic regression takes a tenth of the time of a loop over `glm()` ([report](../../../bench/phase2/REPORT.md)).
3. **Verification.** The supported mistake is **a coefficient that has no finite estimate** (GLM-3), known as separation. It is common when a group is small or an event is rare: none of the treated patients had the event, or everybody above an age bought. `glm()` then reports a coefficient of about 20 with a huge standard error, which reads like "no effect", although the data say the opposite. `aw_glm_check()` finds it, proves its answer from the data, and gives a limit and a p-value that hold in small groups (GLM-10, [experiments](../../../research/glm/)). It also notices a calculation that stopped before the maximum (GLM-1) and names what a redundant predictor is a combination of (GLM-9).
4. **Uncertainty.** `aw_boot_glm()` draws whole cases and estimates all coefficients again. One row of its result is one sample, so its numbers belong together. A difference, a ratio or a predicted probability has to be calculated row by row before its limits are taken; limits of single coefficients cannot be combined.
5. **Reproducibility.** Whoever has the data and the coefficients can check GLM-1 with a few lines of algebra and without Arwad: the totals of the fitted values must equal the totals of the data, column by column. The proof of GLM-3 is part of the result and takes one multiplication: `t(X) %*% m` must be zero, or `X %*% d` must have the right signs.

## Reference cases

The results were calculated with 60 digits by [`certify.py`](certify.py), which knows only the definition above and uses no statistics software. [`cases/cases.csv`](cases/cases.csv) lists the cases and their sources.

| Case | Family | What it is for |
|---|---|---|
| `beetles` | Binomial | Shares with weights (Bliss, 1935) |
| `counts` | Poisson | Two coefficients that are exactly zero (Dobson, 1990) |
| `longley` | Gaussian | Predictors that are nearly combinations of each other; the results agree with all digits that the [NIST certifies](https://www.itl.nist.gov/div898/strd/lls/data/LINKS/v-Longley.shtml) |
| `empty-cell` | Binomial | No finite estimate: a group without any event |
| `apart` | Binomial | No finite estimate: the outcome changes at one value of the predictor |
| `all-zero` | Poisson | No finite estimate: a group with zero counts only |

## The limits

- Other families and links are not specified; `aw_glm_fit()` hands them to `glm.fit()`.
- The laws say that the estimates are those of the model. They do not say that the model is right.
- Predictors that are nearly the same cost digits. Where two columns differ only in the seventh digit, D(b) is right to about seven digits and no longer to nine.
- Standard errors from the covariance matrix are for large samples. With few cases the bootstrap or exact methods are better, and with groups of cases neither holds without further work.

## References

- Albert, A., & Anderson, J. A. (1984). On the existence of maximum likelihood estimates in logistic regression models. *Biometrika*, 71(1), 1–10. https://doi.org/10.1093/biomet/71.1.1
- Barndorff-Nielsen, O. (1978). *Information and exponential families in statistical theory*. Wiley.
- McCullagh, P., & Nelder, J. A. (1989). *Generalized linear models* (2nd ed.). Chapman and Hall.
- Stiemke, E. (1915). Über positive Lösungen homogener linearer Gleichungen. *Mathematische Annalen*, 76, 340–342. https://doi.org/10.1007/BF01458147

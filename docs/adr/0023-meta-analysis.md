# ADR-0023: Meta-analysis with limits that hold for few studies

**Status:** Accepted, 24 December 2026 · **Functions:** `aw_effect()`, `aw_meta()` in [`r/R/meta.R`](../../r/R/meta.R) · **Tests:** [`test-meta.R`](../../r/tests/testthat/test-meta.R) · **Data:** [`research/meta/`](../../research/meta/README.md)

## Context

A meta-analysis combines the effects of several studies. In management, psychology and medicine it is the usual last word on a question, and most have few studies. The random-effects model says that the true effects vary around their mean with a variance tau2. Four things go wrong in practice.

**The limits are too narrow.** The usual ones (DerSimonian and Laird, 1986, with the normal distribution) take tau2 as known. Hartung and Knapp's t values (Knapp and Hartung, 2003) are better, but their distribution depends on tau2 and on how unequal the studies are. We simulated 1,000 meta-analyses without a mean effect for each of 60 cases ([script](../../research/meta/tests.R), [log](../../research/meta/tests.log)); how often, in percent, do the tests find one at the 5% level?

| Studies | tau2, in typical sampling variances | usual (DerSimonian-Laird, normal) | Hartung-Knapp | `aw_meta()` |
|---|---|---|---|---|
| 3 | 0 | 3.4 to 3.9 | 4.8 to 5.3 | 0.0 |
| 3 | 1 | 13.1 to 34.3 | 6.7 to 25.6 | 0.2 to 1.1 |
| 3 | 5 | 20.2 to 29.9 | 7.6 to 20.1 | 2.2 to 5.0 |
| 5 | 0 | 2.9 to 3.7 | 4.7 to 5.3 | 0.0 to 0.2 |
| 5 | 1 | 10.8 to 27.2 | 7.2 to 23.8 | 2.2 to 4.4 |
| 5 | 5 | 13.3 to 18.3 | 6.6 to 13.1 | 3.8 to 5.4 |
| 8 | 0 | 3.4 to 3.7 | 4.8 to 5.3 | 0.0 to 0.8 |
| 8 | 1 | 10.1 to 20.6 | 7.8 to 18.9 | 3.7 to 5.7 |
| 8 | 5 | 9.6 to 12.6 | 5.2 to 8.7 | 2.0 to 4.7 |
| 10 | 0 | 3.1 to 3.7 | 4.5 to 4.9 | 0.7 to 2.5 |
| 10 | 1 | 9.0 to 18.8 | 6.9 to 17.9 | 3.4 to 4.5 |
| 10 | 5 | 9.0 to 10.9 | 5.2 to 7.3 | 4.3 to 5.4 |
| 20 | 0 | 3.4 to 4.2 | 4.5 to 5.3 | 1.6 to 3.7 |
| 20 | 1 | 7.0 to 11.8 | 5.7 to 11.2 | 3.9 to 5.1 |
| 20 | 5 | 6.8 to 7.9 | 5.0 to 5.3 | 4.0 to 5.7 |

**Several effects per study** are often analysed as if they were independent, or one is picked. The three-level model with the normal distribution, and its robust standard errors with a t distribution, count that they belong together, but need many studies:

| Studies | correlation within studies | as independent | three levels, normal | three levels, robust t | `aw_meta()` |
|---|---|---|---|---|---|
| 5 | 0.2 | 10.1 to 37.6 | 1.0 to 12.2 | 6.2 to 11.1 | 0.0 to 3.4 |
| 5 | 0.8 | 28.9 to 46.6 | 4.8 to 14.2 | 8.1 to 13.2 | 0.1 to 3.9 |
| 10 | 0.2 | 10.3 to 29.9 | 1.3 to 10.3 | 6.8 to 9.9 | 1.3 to 5.8 |
| 10 | 0.8 | 27.6 to 37.9 | 3.8 to 10.4 | 7.2 to 8.6 | 2.1 to 5.6 |
| 20 | 0.2 | 11.6 to 28.0 | 0.8 to 8.2 | 5.9 to 8.1 | 1.5 to 5.8 |
| 20 | 0.8 | 26.1 to 37.4 | 4.3 to 8.4 | 6.0 to 7.7 | 3.0 to 5.9 |

**The mean is reported as if it held everywhere.** The limits for the effect in a new study answer that question, and the usual ones miss it in up to 25% of the cases.

**The conclusion can hang on one study, on small studies or on what was not published.** Each check needs another program or package.

## Decision

1. **Restricted maximum likelihood, for many data sets in one call.** With one effect per study the likelihood has one unknown, tau2. The maximum is searched for thousands of data sets at the same time, as products of matrices in plain R: the best of 21 values of tau2, then Newton's method with exact derivatives inside the interval that has the maximum. A native function did this first; the products replaced it, because data sets that share their studies gain little from a compiled loop, and without it the first call needs no compiler. 200,000 meta-analyses of 20 studies take 3.8 seconds, all 65,519 subsets of 16 studies 1.8 seconds, and a complete analysis with all checks 0.4 seconds ([script](../../research/meta/speed.R), [log](../../research/meta/speed.log)). With several effects per study a native function has two variances, between studies (tau2) and within them (omega2), and a correlation `rho` of the sampling errors of a study (Pustejovsky and Tipton, 2022), by a closed form of the inverse for each study. The regressors are made orthogonal first, so the unit of a moderator does not matter. The search ends by the size of its step: near a flat maximum the likelihood stops rising long before tau2 is exact.
2. **Ten studies or more, mean effect: the signs of the studies.** If there is no mean effect and the true effects lie symmetrically around it, each study's effect could as well have had the other sign. The p-value is the share of the combinations of signs whose score statistic is at least as large (Follmann and Proschan, 1999): all combinations up to 13 studies, `B` random ones with more. It holds whatever tau2 is, without the normal distribution, and for studies with several effects whatever their correlation, because the signs of whole studies are flipped. The limits are all means that this test does not reject.
3. **Fewer studies, and moderators of whole studies: the largest p-value.** With few studies there are too few combinations. The t value of Knapp and Hartung is compared with simulated data sets for 14 values of tau2 from zero to 200 times a typical sampling variance, and the largest p-value counts, so that it is right whatever tau2 is. Values of tau2 that are clearly too small or too large for the data do not count; 2% of the error probability pays for excluding them (Berger and Boos, 1994). Michael et al. (2019) invert an exact test over all pairs of mean and tau2; here one simulation does for all means, because the distribution depends on the sizes of the studies only, and also for the coefficients of moderators, where nothing comparable exists.

   If studies have several effects, a moderator that is the same for all effects of a study compares whole studies, as treatments of whole plots are compared in a split-plot experiment. The effects of each study are averaged first, with less weight for imprecise ones, for any number of studies, and with fewer than ten studies also for the mean effect. The variance of an average depends on tau2, omega2 and the correlation of the sampling errors. All combinations of seven values of tau2, six of omega2 and the correlations 0 and 1 are tried, and the largest p-value counts.
4. **Never narrower than the sampling errors allow.** A few effects that are alike by chance give Knapp and Hartung's standard error near zero. Its scale factor is at least 1 here, and the p-value of the signs is never smaller than that of the common effect model. The p-value of the wild bootstrap (decision 5) is never smaller than the sampling errors alone give, whatever their correlation within the studies is. When the studies are more alike than chance explains (p < 0.025), the verdict asks whether the sampling variances are right; a standard deviation used as a standard error is a common mistake.
5. **Moderators that differ within studies: two tests, and the more careful one counts.** The first is the wild bootstrap of whole studies (Joshi, Pustejovsky and Beretvas, 2022), from the model with the tested value, for one coefficient or several together. Its limits are all values that the test does not reject. The short way, the estimate plus and minus a quantile times the standard error, holds only when many studies decide about a coefficient; if one study decides nearly alone, it gives narrow limits although nothing is known. The second is the t test with robust standard errors for few clusters: the correction CR2 (Bell and McCaffrey, 2002) with Satterthwaite's degrees of freedom (Tipton, 2015), and Hotelling's test HTZ for several coefficients (Pustejovsky and Tipton, 2018). Each of them alone finds too many effects in some designs, in the simulation below up to 8.2% and up to 7.0%; when the more careful one counts, it is 6.3%. If one study alone decides about such a coefficient, no test can help: p = 1 and no limits, and the verdict names the study.
6. **The effect in a new study.** tau2 is drawn from its confidence distribution, which comes from the exact distribution of Q (Viechtbauer, 2007; Nagashima, Noma and Furukawa, 2019), so the limits count that tau2 is not known. They always include the limits of the mean effect: where the mean can be, the effect in a new study can be too. The limits of the mean hold for the worst tau2 and those for a new study for tau2 on average, so without this rule the second would be narrower than the first in up to 84% of the meta-analyses of three to eight studies.
7. **The conclusion is repeated with other choices,** as in [ADR-0021](0021-interrupted-time-series.md): every tau2 that fits the data, other correlations within studies, without each study, without the normal distribution. For few studies and for moderators, the test for a given tau2 is the t test of Knapp and Hartung that is exact if this tau2 is the true one. Its p-value is never smaller than the main one, which counts that nobody knows tau2: knowing less cannot give more evidence. The mean effects of all subsets with at least half of the studies (Olkin, Dahabreh and Trikalinos, 2012) show what reviews would have found that missed some of them. The verdict says whether the conclusion is the same, whether it needs all of the studies, whether only the evidence is weaker, or whether it depends on the choice. "Needs all of the studies" has its own words because with few studies leaving one out nearly always costs the significance; that is a property of few studies and not a doubt about the result.
8. **Small studies.** Egger's test compares the effects with their standard errors. For correlations, standardised mean differences and ratios the standard error contains the effect (Fisher's z is the exception), and the test can find a bias that is not there:

| Measure | studies | Egger, no effect | Egger, mean effect 0.8 | `aw_meta()`, no effect | `aw_meta()`, mean effect 0.8 |
|---|---|---|---|---|---|
| standardised mean difference | 10 | 4.4 to 8.6 | 4.6 to 7.2 | 2.0 to 4.0 | 2.2 to 2.8 |
| standardised mean difference | 20 | 4.2 to 5.4 | 6.6 to 8.8 | 2.0 to 2.8 | 2.8 to 3.0 |
| odds ratio | 10 | 4.2 to 7.0 | 5.6 to 6.2 | 1.0 to 2.8 | 1.4 to 2.4 |
| odds ratio | 20 | 4.6 to 4.8 | 4.6 to 5.0 | 2.6 | 2.6 to 3.4 |
| correlation (Fisher's z) | 10 | 4.2 to 7.6 | 5.0 to 8.2 | 1.6 to 3.0 | 1.8 to 4.2 |
| correlation (Fisher's z) | 20 | 4.6 to 7.0 | 3.4 to 8.0 | 2.8 to 4.4 | 2.6 to 5.8 |

   `aw_effect()` returns the part of the variance that comes from the numbers of persons alone, and the test uses that (Pustejovsky and Rodgers, 2019; for a study with several effects, their average), with the p-values of decision 3, or of decision 5 beside moderators that differ within studies. It needs ten studies.
9. **Unpublished studies.** Trim and fill (Duval and Tweedie, 2000), and how many times more often significant results must have been published than others to explain the effect alone (Mathur and VanderWeele, 2020).
10. **Mean proportions have limits but no p-value.** A mean of one half is not the absence of an effect.
11. **The usual results are printed too,** so that a reader can compare with earlier papers and other programs.

## Simulation

1,000 meta-analyses for each case, so the simulation error of 5% is 0.7 points, and 10,000 (0.2 points) where many p-values can be calculated together, as for the largest p-value of decision 3. The studies' variances differ as in practice or more: one large study among small ones, half of them ten times larger, evenly spread over a factor of 50, one a hundred times larger; tau2 is zero, one or five times a typical sampling variance.

How often the tests find an effect of a moderator that has none, in percent, with one effect per study and with several. "A result" differs between the effects of a study, the others do not:

| Studies | effects per study | moderator | normal | Hartung-Knapp, or robust t | wild bootstrap | robust CR2 | `aw_meta()` |
|---|---|---|---|---|---|---|---|
| 8 | one | a number | 3.7 to 12.4 | 4.7 to 7.8 | 1.0 to 6.0 |  | 0.4 to 5.0 |
| 8 | one | two groups of equal size | 3.8 to 12.3 | 5.3 to 8.5 | 1.9 to 8.0 |  | 0.3 to 4.8 |
| 8 | one | two studies against the others | 3.7 to 13.5 | 4.8 to 8.9 | 1.5 to 6.6 |  | 0.3 to 5.1 |
| 12 | one | a number | 3.7 to 9.4 | 4.5 to 7.5 | 1.2 to 6.7 |  | 1.1 to 4.5 |
| 12 | one | two groups of equal size | 3.8 to 10.1 | 4.6 to 7.8 | 2.4 to 7.7 |  | 1.1 to 5.0 |
| 12 | one | two studies against the others | 3.8 to 11.0 | 4.7 to 8.4 | 0.6 to 7.0 |  | 0.5 to 4.8 |
| 25 | one | a number | 3.9 to 7.4 | 4.6 to 6.3 | 2.8 to 6.0 |  | 1.9 to 5.0 |
| 25 | one | two groups of equal size | 4.0 to 7.2 | 4.7 to 6.3 | 3.1 to 6.7 |  | 2.3 to 5.1 |
| 25 | one | two studies against the others | 3.7 to 8.6 | 4.6 to 7.6 | 0.0 to 2.1 |  | 1.3 to 5.0 |
| 6 | several | a number | 2.6 to 14.1 | 7.4 to 14.7 | 0.3 to 4.7 | 3.3 to 6.3 | 0.0 to 2.1 |
| 6 | several | two groups of equal size | 2.8 to 17.1 | 11.5 to 17.6 | 0.0 | 1.9 to 6.8 | 0.0 to 5.1 |
| 6 | several | two studies against the others | 2.5 to 16.1 | 8.1 to 15.4 | 0.0 | 1.6 to 5.4 | 0.0 to 3.5 |
| 10 | several | a number | 2.6 to 11.1 | 10.9 to 15.1 | 3.4 to 6.8 | 2.5 to 6.3 | 0.4 to 4.5 |
| 10 | several | two groups of equal size | 2.5 to 11.4 | 8.1 to 10.6 | 4.8 to 7.0 | 3.0 to 6.2 | 0.5 to 4.5 |
| 10 | several | two studies against the others | 3.2 to 13.1 | 9.5 to 24.2 | 1.0 to 6.9 | 0.9 to 4.4 | 0.1 to 3.4 |
| 20 | several | a number | 2.3 to 8.4 | 6.7 to 9.5 | 3.7 to 6.0 | 3.7 to 6.1 | 1.6 to 4.6 |
| 20 | several | two groups of equal size | 3.2 to 7.5 | 5.2 to 7.9 | 4.4 to 5.3 | 4.3 to 5.3 | 1.7 to 4.6 |
| 20 | several | two studies against the others | 2.5 to 8.2 | 14.1 to 33.9 | 0.0 to 2.4 | 0.1 to 0.9 | 0.2 to 3.2 |
| 6 | several | a result | 3.2 to 11.8 | 9.4 to 28.3 | 0.0 to 2.1 | 0.6 to 3.5 | 0.0 to 0.5 |
| 6 | several | two groups, beside a result | 2.6 to 18.0 | 3.2 to 10.7 | 1.4 to 5.2 | 2.2 to 6.4 | 0.2 to 2.8 |
| 6 | several | a result, beside two groups | 3.4 to 11.4 | 5.9 to 20.8 | 0.0 to 2.2 | 0.9 to 3.6 | 0.0 to 0.7 |
| 6 | several | both together |  |  | 1.8 to 4.6 | 0.0 to 1.1 | 0.0 to 0.5 |
| 10 | several | a result | 4.2 to 9.2 | 7.4 to 35.6 | 0.0 to 5.8 | 0.6 to 5.3 | 0.0 to 3.1 |
| 10 | several | two groups, beside a result | 2.2 to 13.2 | 4.9 to 10.4 | 3.8 to 8.2 | 3.1 to 6.1 | 1.7 to 5.4 |
| 10 | several | a result, beside two groups | 4.4 to 9.1 | 6.0 to 32.7 | 0.2 to 5.8 | 0.9 to 5.0 | 0.0 to 3.3 |
| 10 | several | both together |  |  | 4.2 to 7.4 | 0.2 to 3.9 | 0.0 to 3.5 |
| 20 | several | a result | 4.1 to 8.4 | 5.3 to 43.0 | 0.0 to 7.4 | 0.9 to 6.9 | 0.0 to 6.0 |
| 20 | several | two groups, beside a result | 2.9 to 9.1 | 4.8 to 7.8 | 4.0 to 6.8 | 4.0 to 7.0 | 3.1 to 6.3 |
| 20 | several | a result, beside two groups | 4.1 to 8.3 | 4.6 to 41.6 | 0.0 to 6.9 | 0.7 to 6.8 | 0.0 to 5.7 |
| 20 | several | both together |  |  | 3.1 to 6.6 | 0.6 to 6.0 | 0.5 to 5.0 |

Effects from simulated persons, where the variances are estimated as well (`aw_effect()`; correlations, standardised mean differences and odds ratios, 5 to 20 studies, with and without a mean effect):

| Measure | studies | usual | Hartung-Knapp | `aw_meta()` |
|---|---|---|---|---|
| standardised mean difference | 5 | 4.2 to 12.1 | 5.8 to 6.9 | 0.1 to 3.5 |
| standardised mean difference | 10 | 3.7 to 8.5 | 4.7 to 5.8 | 1.9 to 4.4 |
| standardised mean difference | 20 | 3.5 to 8.0 | 4.0 to 6.9 | 2.8 to 5.9 |
| odds ratio | 5 | 2.9 to 8.2 | 3.6 to 6.5 | 0.1 to 2.0 |
| odds ratio | 10 | 2.5 to 8.3 | 4.3 to 7.2 | 1.1 to 3.9 |
| odds ratio | 20 | 4.5 to 8.3 | 5.7 to 6.5 | 3.7 to 5.1 |
| correlation (Fisher's z) | 5 | 3.2 to 14.5 | 4.5 to 7.1 | 0.3 to 4.9 |
| correlation (Fisher's z) | 10 | 3.9 to 9.8 | 5.2 to 5.9 | 2.4 to 5.2 |
| correlation (Fisher's z) | 20 | 3.4 to 7.1 | 4.2 to 5.5 | 3.0 to 4.9 |

The price is width. With 5 to 20 studies that differ in size as in practice, the median width of the limits for the mean effect is 1.0 to 1.4 times that of Hartung and Knapp's limits, with three studies up to 2.0 times. When one study is a hundred times larger than the others it is up to 3.6 times, and there theirs are wrong in up to 26% of the cases. The limits for a new study miss its effect in up to 7.2% of the cases, most often with 10 to 20 studies that differ little; the usual ones in up to 25%.

What the verdict says ([script](../../research/meta/verdicts.R), [log](../../research/meta/verdicts.log)):

In percent of the simulated meta-analyses, 100 for each line of the log:

| | studies | the same | needs all of the studies | weaker with another choice | depends on the choice |
|---|---|---|---|---|---|
| an effect is there and shown | 5 | 10 to 59 | 39 to 74 | 2 to 20 | 0 |
| | 8 | 59 to 85 | 15 to 30 | 0 to 12 | 0 |
| | 12 | 66 to 97 | 3 to 21 | 0 to 13 | 0 |
| | 25 | 74 to 98 | 1 to 14 | 0 to 11 | 0 |
| no effect is there and none shown | 5 to 25 | 85 to 100 | 0 | 0 to 15 | 0 |

"It depends on the choice" never appears, as it should be: these data have one effect or none. With five studies about half of the conclusions need all of them.

## Equivalence

- `metafor` 5.0-1: coefficients, standard errors, likelihood, tau2, I2, Q, the limits of tau2 and the p-values of the usual methods within 1e-9, with and without moderators; ten effect measures of `escalc()` within 1e-9.
- Several effects per study: `rma.mv()` stops its search earlier. At its variances our coefficients, standard errors and robust standard errors are the same within 1e-9, and our likelihood is never lower.
- `clubSandwich` 0.7.1: the robust standard errors CR2, Satterthwaite's degrees of freedom, and the p-values for one and for several coefficients within 1e-9 ([script](../../research/meta/equivalence.R), [log](../../research/meta/equivalence.log)). Only when a study has a very precise and a very imprecise effect they differ, because `clubSandwich` then leaves the precise one out: in the example at the end of the log its standard error is 0.047 for variances of 1 and 0.0001 and 0.00015 for 1 and 0.00001; ours are 0.047 and 0.015. (`metafor` warns about variances that differ so much.)
- Both calculations of the likelihood, and the robust standard errors, against the model written out in R with the full covariance matrix, within 1e-9; no other tau2 has a higher likelihood.
- The combinations of signs, the largest p-value, the wild bootstrap and its limits against the same written out in R.
- Results do not change with the unit of the effects or of a moderator, or with the order of the rows, within 1e-8. With one study left out of a model with two variances, and for the subsets, the agreement is 1e-7. These two tolerances are looser than the 1e-9 of [ADR-0004](0004-numerical-equivalence-gate.md) because the search ends at a slightly different tau2 when it starts elsewhere: near the maximum the likelihood is flat, and its derivative is known only to the precision of the numbers.

## Clean-room record

Sources: the papers cited here, the help pages of metafor, meta and metadat, and what these packages and clubSandwich return. Our own: one simulation of the t value for all means and coefficients with the largest p-value over tau2, and the averages with the largest p-value over both variances and the correlation (decision 3), the limits of the wild bootstrap from all values that it does not reject, and the rule that the more careful of two tests counts (decision 5), the lower bounds for the p-values (decision 4) and the search for many data sets at the same time (decision 1).

## Consequences

- With few studies the limits are wider than usual ones. That is the price of limits that hold.
- With two to four studies hardly any effect can be shown. The output says how little is known instead of hiding it.
- The sign test assumes that the true effects lie symmetrically around their mean. With clearly skewed effects it can be wrong; the median would then be the better question.
- `rho` is assumed, not estimated: papers seldom report the correlation of their outcomes. For the mean effect of ten or more studies the test holds whatever it is.

## References

- Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard errors for linear regression with multi-stage samples. *Survey Methodology*, 28(2), 169-181.
- Berger, R. L., & Boos, D. D. (1994). P values maximized over a confidence set for the nuisance parameter. *Journal of the American Statistical Association*, 89(427), 1012-1016.
- DerSimonian, R., & Laird, N. (1986). Meta-analysis in clinical trials. *Controlled Clinical Trials*, 7(3), 177-188.
- Duval, S., & Tweedie, R. (2000). Trim and fill: A simple funnel-plot-based method of testing and adjusting for publication bias in meta-analysis. *Biometrics*, 56(2), 455-463.
- Follmann, D. A., & Proschan, M. A. (1999). Valid inference in random effects meta-analysis. *Biometrics*, 55(3), 732-737.
- Joshi, M., Pustejovsky, J. E., & Beretvas, S. N. (2022). Cluster wild bootstrapping to handle dependent effect sizes in meta-analysis with a small number of studies. *Research Synthesis Methods*, 13(4), 457-477.
- Knapp, G., & Hartung, J. (2003). Improved tests for a random effects meta-regression with a single covariate. *Statistics in Medicine*, 22(17), 2693-2710.
- Mathur, M. B., & VanderWeele, T. J. (2020). Sensitivity analysis for publication bias in meta-analyses. *Journal of the Royal Statistical Society Series C*, 69(5), 1091-1119.
- Michael, H., Thornton, S., Xie, M., & Tian, L. (2019). Exact inference on the random-effects model for meta-analyses with few studies. *Biometrics*, 75(2), 485-493.
- Nagashima, K., Noma, H., & Furukawa, T. A. (2019). Prediction intervals for random-effects meta-analysis: A confidence distribution approach. *Statistical Methods in Medical Research*, 28(6), 1689-1702.
- Olkin, I., Dahabreh, I. J., & Trikalinos, T. A. (2012). GOSH - a graphical display of study heterogeneity. *Research Synthesis Methods*, 3(3), 214-223.
- Pustejovsky, J. E., & Rodgers, M. A. (2019). Testing for funnel plot asymmetry of standardized mean differences. *Research Synthesis Methods*, 10(1), 57-71.
- Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for cluster-robust variance estimation and hypothesis testing in fixed effects models. *Journal of Business & Economic Statistics*, 36(4), 672-683.
- Pustejovsky, J. E., & Tipton, E. (2022). Meta-analysis with robust variance estimation: Expanding the range of working models. *Prevention Science*, 23(3), 425-438.
- Tipton, E. (2015). Small sample adjustments for robust variance estimation with meta-regression. *Psychological Methods*, 20(3), 375-393.
- Viechtbauer, W. (2007). Confidence intervals for the amount of heterogeneity in meta-analysis. *Statistics in Medicine*, 26(1), 37-52.

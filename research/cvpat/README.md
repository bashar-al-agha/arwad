# Comparing two PLS-SEM models: experiments on the folds

Does a comparison with CVPAT see the models, or the random folds? For the [specification](../../spec/methods/cvpat-pair/README.md) and
[ADR-0027](../../docs/adr/0027-same-folds.md).

- [`folds.R`](folds.R) makes the tables of parts 1 to 3. Output: [`folds.log`](folds.log). It needs the package `seminr` and runs in
  about 8 minutes on four cores of a GitHub machine, from the repository root:
  `Rscript research/cvpat/folds.R > research/cvpat/folds.log`
- [`formula.R`](formula.R) checks the formula of part 4. Output: [`formula.log`](formula.log). It needs nothing but R and runs in
  about 10 minutes

*Separate folds* means that the second model gets folds of its own, as in `seminrExtras` 1.0.4. *Same folds* means that both
models predict each case from the same training cases (`same_folds = TRUE`). All tests are two-sided at 5%, with 10 folds and
1,000 bootstrap resamples, for the mean over all targets.

## 1. A model compared with itself

| Cases | Repetitions | Surveys | Separate folds: p < 0.05 | Separate folds: variance of t | Same folds: difference |
|---:|---:|---:|---:|---:|---:|
| 50 | 1 | 2,000 | 17.4% | 2.13 | always 0 |
| 100 | 1 | 2,000 | 18.9% | 2.28 | always 0 |
| 250 | 1 | 2,000 | 19.1% | 2.26 | always 0 |
| 500 | 1 | 2,000 | 19.4% | 2.31 | always 0 |
| 100 | 10 | 400 | 17.8% | 2.02 | always 0 |
| 250 | 10 | 400 | 17.5% | 2.16 | always 0 |

Part 4 explains these numbers.

## 2. Two different models

Simulated surveys with four concepts and three questions each. *Useless*: the second model has one more path, which is 0 in
truth, so it predicts a little worse. *Useful*: this path is 0.25 in truth. *Rivals*: two models that are equally good in truth.
*Better* and *worse*: how often the second model is significantly better or worse than the first. *Other seed*: how often a
second seed changes the conclusion (better, worse, no difference) for the same survey.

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

## 3. The mobi data of seminr

Two models for the same 250 cases, 10 folds, one repetition, 200 seeds:

| | Difference between the models | Its standard deviation over the seeds | p |
|---|---:|---:|---:|
| Separate folds | −0.040 to 0.050 | 0.0176 | 0.15 to 1.00 |
| Same folds | −0.015 to 0.035 | 0.0100 | 0.29 to 1.00 |

## 4. Where the numbers of part 1 come from

For a linear regression with many cases and errors of equal variance the answer can be derived. Let *X* be the predictors with p columns (the constant is one
of them), *e* the residuals with variance σ², and K the number of folds. *X_F* and *e_F* are the rows of one fold.

1. Without its fold, case *i* has the error *e_i* + *x_i*′ (*X*′*X* − *X_F*′*X_F*)⁻¹ *X_F*′*e_F*. With many cases every fold holds
   about 1/K of *X*′*X*. The error is then *e_i* + g · *x_i*′*B_F*, with g = 1/(K − 1) and *B_F* = (*X_F*′*X_F*)⁻¹ *X_F*′*e_F*.
2. Its square is *e_i*² + 2g · *e_i x_i*′*B_F* + g² (*x_i*′*B_F*)². The first term is the same for every split. Added over the cases
   of the fold, the other two give (2g + g²) *Q_F*, with *Q_F* = *e_F*′*X_F* (*X_F*′*X_F*)⁻¹ *X_F*′*e_F*.
3. The sum of all differences between two splits is therefore (2g + g²)(Q₁ − Q₂), where Q₁ and Q₂ add up the *Q_F* of each split.
   *X*′*e* = 0 takes away one fold. So with more and more cases Q₁/σ² and Q₂/σ² become independent chi-squared variables with p(K − 1)
   degrees of freedom. With R repetitions these are ν = R · p · (K − 1).
4. The standard error comes from the sum of the squared differences. In a single case only the term 2g · *e_i x_i*′*B_F* matters, and
   the sum is 4g²σ²(Q₁ + Q₂).
5. So t² = c² (Q₁ − Q₂)² / (σ²(Q₁ + Q₂)) with c = 1 + g/2 = (2K − 1)/(2K − 2). Its mean, the variance of t, is **c² · 2ν/(ν + 1)**.

A valid test has 1 there. The factor 2 comes from counting each pair of cases twice in the sum but not in the standard error,
and c from the change of the model that all cases of a fold share. The number of cases does not occur in the formula.

**If the variance of the errors depends on the predictors,** each of p directions has its own variance λ_j, and t² becomes
c² (Σ λ_j D_j)² / Σ λ_j² S_j, where D_j and S_j are the difference and the sum of two independent chi-squared variables with
ν₁ = R(K − 1) degrees of freedom. Its mean is c² (2ν₁ + 2(1 − E Σ a_j²)) / (ν₁ + 1), where a_j = λ_j² S_j / Σ λ_k² S_k are shares that
add up to 1. So the variance of t is never below c² · 2ν₁/(ν₁ + 1), the value for p = 1, and always below 2c². With 10 folds and one
repetition it lies between 2.0 and 2.2, and with more repetitions closer to 2.2.

Simulated with 500 cases, each data set compared with itself:

| Folds | Coefficients | Repetitions | Variance of t: simulated | Formula | p < 0.05: simulated | Formula |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 1 | 3.50 | 3.60 | 31.6% | 31.8% |
| 3 | 4 | 1 | 2.74 | 2.78 | 24.3% | 24.8% |
| 5 | 4 | 1 | 2.40 | 2.38 | 21.1% | 20.8% |
| 10 | 4 | 1 | 2.18 | 2.17 | 18.5% | 18.5% |
| 20 | 4 | 1 | 2.08 | 2.08 | 17.2% | 17.5% |
| 10 | 1 | 1 | 2.05 | 2.01 | 17.7% | 17.1% |
| 10 | 2 | 1 | 2.11 | 2.11 | 18.1% | 18.0% |
| 10 | 8 | 1 | 2.16 | 2.20 | 18.7% | 18.7% |
| 5 | 4 | 10 | 2.57 | 2.52 | 22.8% | 21.7% |
| 10 | 4 | 10 | 2.21 | 2.22 | 18.8% | 18.9% |

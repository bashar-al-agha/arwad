# Pairing the observations of two CVPAT models

**Version 2**, 2 January 2027 · **In R** `aw_assess_cvpat_compare(..., case_ids = ..., same_folds = TRUE)`

## The question

Can the losses at row *i* be compared as measurements of the same outcomes
for the same case, and do both come from the same training cases? Two equal
sample sizes answer neither question.

## Inputs and result

The inputs are two supported first-order PLS models and the case keys saved
in each model's fitted row order. Keys are plain nonblank strings in both
vectors or positive whole numbers below 2^53 in both. Character keys retain
leading zeros. Integers and doubles denote the same numeric key.
Names attached to vectors and row names play no role.

The input check succeeds exactly when the first two laws hold. Otherwise
the comparison stops before drawing folds. A successful comparison returns
the ordinary CVPAT table. Omitting the key list keeps the compatibility path.

Pairing failures signal an `aw_cvpat_pair_error` condition. Its `reason`
field is one of `invalid_ids`, `duplicate_ids`, `case_set`, `case_order`,
`row_count`, `target_definition`, `target_columns`, `target_values` or
`shared_values`. Programs can use `tryCatch()` to handle these failures
without parsing the message. The condition omits case keys and observed values.

`same_folds = TRUE` needs no keys. Without them it compares what the rows hold:
the targets, their modes and their values in `data`, then the values and gaps of
every indicator that both models use in `rawdata`. It stops where they differ.
Two cases that agree in all these indicators can still have changed places. Only
keys show that.

## The folds

Cross-validation predicts case *i* from a model estimated without the fold of
case *i*. Write T(*i*) for the cases outside this fold, and L₁ and L₂ for the
losses of the established and the alternative model. The test looks at the mean
of one difference for each case:

- **The same folds:** d(*i*) = L₂(*i*, T(*i*)) − L₁(*i*, T(*i*)). Only the models differ.
- **Separate folds:** d(*i*) = L₂(*i*, T₂(*i*)) − L₁(*i*, T₁(*i*)), with T₁ and T₂ from
  two random splits. The models differ, and so do their training cases.

Liengaard et al. (2021, p. 367) split the cases once and describe the test as a
form of the paired t-test in which each observation is treated with a different
model. That is the first line, and the usual design for comparing two models on
the same data (Raschka, 2018, sections 4.9 and 4.10).

Separate folds add noise that the test does not fully see. Two cases in the same
fold are missing in the model that predicts the other one, so the product of
their errors enters d for both of them. The sum of all d(*i*) therefore varies
more than its standard error says, which treats the d(*i*) as independent.

If a model is compared with itself, this noise is all there is in d. For a linear
regression with p coefficients, many cases and errors of equal variance, K folds
and R repetitions, t then has the variance

> c² · 2ν / (ν + 1), with c = (2K − 1) / (2K − 2) and ν = R · p · (K − 1),

where the test expects 1 ([derivation and check](../../../research/cvpat/README.md#4-where-the-numbers-of-part-1-come-from)).
With 10 folds that is 2.0 to 2.2, and p < 0.05 occurs in 17 to 19% of the
comparisons, whatever the number of coefficients, cases and repetitions.
Simulated PLS-SEM surveys gave 2.0 to 2.3 and 17 to 19%. The more two models
differ, the smaller is the part of this noise
([experiments](../../../research/cvpat/README.md)).

## Laws

| Law | Statement | Tolerance |
|---|---|---|
| PAIR-1 | **Keys.** Both key vectors are nonempty and valid, contain no duplicates and agree at every position. | exact |
| PAIR-2 | **Targets.** Each key vector covers the rows of both data representations. The targets agree by name, including their indicator assignments and modes. The finite numeric values of each target indicator agree by row between models in both representations. | exact |
| PAIR-3 | **Preservation.** With accepted inputs, `same_folds = FALSE`, the same starting random state and the same arguments, the table and final random state equal those of the original comparison. | exact |
| PAIR-4 | **The same training rows.** With `same_folds = TRUE`, the losses of each model are those of its own cross-validation after the same seed. So both models predict row *i* from the same training rows, and a model compared with itself has a difference of 0 for every target. | losses 1e-12, difference exact |
| PAIR-5 | **Exchange.** With `same_folds = TRUE`, exchanging the models exchanges their losses and changes the sign of the difference and of t. The two-sided p-value stays the same. | exact |
| PAIR-6 | **Nothing to test.** With `same_folds = TRUE`, a target that both models predict identically has a difference of 0 and neither t nor p, in every unit of measurement. This happens, for example, if only the order of the constructs differs. `Overall` is identical only if every target is. | for each case and each indicator: root of the mean squared error over the repetitions equal within 1e-9 of the indicator's standard deviation |

Without PAIR-6 the test would look at the rounding of the computer, which can
give any p-value.

Target definitions must be unambiguous. Each indicator occurs once and
each target has a single recorded mode: A, B, C or UNIT (unit weights).
`Overall` is reserved for the aggregate. Declaration order and exogenous inputs may
differ. Compare the models' `rawdata` fields to one another and likewise
their `data` fields.

## Reference cases

For three rows over 0 through 3, with zero invalid, exactly six of the
4,096 pairs of key vectors pass. Each is a permutation of 1, 2 and 3 paired
with itself. The [generator](../../../scripts/flat.R) records decisions of
the installed R package. The [Blood test](../../../verify/blood/cvpat_pair_tests.blood)
checks every decision independently and challenges the rule with a swapped pair.

For a separate example take six losses 0.10, 0.20, …, 0.60 and 0.11, 0.22, …,
0.66. The mean of the first minus the second is −0.035 in every order.
The exact standard error of a bootstrap mean of six paired differences
is the population standard deviation of the differences divided by √6.
It goes from 0.006972167 to 0.146415505 if the second vector is reversed
and paired by position. These are illustrative bootstrap calculations.
Run `Rscript research/verification/pairing-demo.R` from the repository root
to enumerate all 720 orders and all 46,656 resamples at both extremes.

## Five principles and limits

1. **Compatibility.** The check is opt-in. An accepted input uses the existing calculation.
2. **Performance.** Check the inputs once before fitting folds.
3. **Verification.** Stop on inconsistent evidence without printing keys or observations.
4. **Uncertainty.** Preserve the dependence of within-case differences, and keep the difference between two random splits out of them. Repeated draws during resampling are legitimate.
5. **Reproducibility.** Retain keys through all filtering steps and record the seed and preprocessing.

Fresh row numbers assigned independently after sorting can conceal a swap.
Matching supplied keys cannot prove their provenance, equivalent
preprocessing, independence, or absence of leakage. Without
`same_folds = TRUE` the two sets of folds use successive draws, as in
`seminrExtras`. Also with the same folds, the cases of one fold share their
training cases, which no estimate of the standard error from one
cross-validation takes fully into account (Bengio & Grandvalet, 2004).

## References

- Bengio, Y., & Grandvalet, Y. (2004). No unbiased estimator of the variance of k-fold cross-validation. *Journal of Machine Learning Research*, 5, 1089–1105.
- Liengaard, B. D., Sharma, P. N., Hult, G. T. M., Jensen, M. B., Sarstedt, M., Hair, J. F., & Ringle, C. M. (2021). Prediction: Coveted, yet forsaken? Introducing a cross-validated predictive ability test in partial least squares path modeling. *Decision Sciences*, 52(2), 362–392. https://doi.org/10.1111/deci.12445
- Raschka, S. (2018). Model evaluation, model selection, and algorithm selection in machine learning. https://arxiv.org/abs/1811.12808

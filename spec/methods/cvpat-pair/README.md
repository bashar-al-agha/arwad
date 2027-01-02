# Pairing the observations of two CVPAT models

**Version 1**, 2 January 2027 · **In R** `aw_assess_cvpat_compare(..., case_ids = ...)`

## The question

Can the losses at row *i* be compared as measurements of the same outcomes
for the same case? Two equal sample sizes do not answer this question.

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
`row_count`, `target_definition`, `target_columns` or `target_values`.
Programs can use `tryCatch()` to handle these failures without parsing
the message. The condition omits case keys and observed values.

## Laws

| Law | Statement | Tolerance |
|---|---|---|
| PAIR-1 | **Keys.** Both key vectors are nonempty and valid, contain no duplicates and agree at every position. | exact |
| PAIR-2 | **Targets.** Each key vector covers the rows of both data representations. The targets agree by name, including their indicator assignments and modes. The finite numeric values of each target indicator agree by row between models in both representations. | exact |
| PAIR-3 | **Preservation.** With accepted inputs, the same starting random state and the same arguments, the table and final random state equal those of the original comparison. | exact |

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
4. **Uncertainty.** Preserve the dependence of within-case differences. Repeated draws during resampling are legitimate.
5. **Reproducibility.** Retain keys through all filtering steps and record the seed and preprocessing.

Fresh row numbers assigned independently after sorting can conceal a swap.
Matching supplied keys cannot prove their provenance, shared folds, equivalent
preprocessing, independence, or absence of leakage. The two sets of folds
still use successive draws. This specification covers input pairing only.

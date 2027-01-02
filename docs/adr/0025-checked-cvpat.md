# ADR 0025 — Check the inputs to paired CVPAT comparisons

**Status** Proposed for project lead review.

## Context

The comparison subtracts per-observation losses by row. Equal lengths and a
shared pool of indicators do not establish that a row denotes the same case or
that each target measures the same outcome. A permutation can preserve both
mean losses while changing the variance of their paired differences.

## Decision

Add an optional `case_ids` argument to `aw_assess_cvpat_compare()`. Require
two explicit vectors of keys in the fitted row orders. Reject missing, repeated,
or differently ordered keys. Compare the indicator assignment and measurement
mode for each target and check the observed target values in both fitted
objects before any resampling. Never silently reorder a fitted model.
Keep the default call and the existing numerical engines unchanged.

Use R for enforcement at the API boundary. Keep the optional Blood experiment
under `research/verification/` to test the ordered-key rule on opaque positive
integers. No compiler, new package dependency, user identifiers or subprocess
are required by the R package for this experiment. Retain the Goose kernels.

## Consequences

Checked calls can reject pairs the compatibility path accepts. A key supplied
after a sort cannot establish the original identity of a row. Users must carry
a stable key through filtering and fitting. The check does not establish
common folds, independence, absence of leakage, or correctness of the study
design. It preserves the reference procedure's sequential random draws.
Any future change to partitions or the test statistic needs separate evidence.

# Optional Blood experiment for CVPAT row pairing

`arwadrows.paired_count(a, b)` checks whether two per-case loss vectors have matching row keys. It returns the row count on success. It rejects empty inputs, different lengths, missing IDs, reordered or replaced rows, and duplicates. Row positions in errors start at 1. The first unequal pair is reported as a mismatch, even if one ID also repeats.

Assign positive, opaque `u64` IDs using **one shared mapping** before any filtering or reordering. Keep the IDs attached to their rows. Zero means missing. Numbering each table independently after sorting would hide a mismatch. All test inputs are synthetic.

The R package runs independently of this experiment. The Blood library receives no outcomes or model data. It cannot verify the source of the keys, target definitions, folds, or how the losses were computed. Apply this rule to unique case rows before resampling. Repeated draws are valid in a bootstrap.

## Validation

The source was reviewed against the [Blood v0.0.26 testing guide](https://github.com/anomalyco/blood/blob/v0.0.26/docs/guide/testing.md). A Blood compiler was unavailable during preparation. Compilation and both test runs are pending.

From this directory, record the compiler version and run the checks.

```sh
blood --version
blood check
blood test
blood test --engine native
```

Both test engines should pass all seven tests. These include a check of all 256 pairs of length-two vectors over IDs 0–3 and a generated swap test.

## Optional comparison with R

With R and Blood on `PATH`, run this from the repository root.

```sh
Rscript --vanilla research/verification/crosscheck.R
```

The script checks 15 fixed synthetic pairs with `aw_cvpat_check_ids()`, including empty, unequal, reordered, duplicate and zero keys. The largest valid shared key is 2^53 − 1. It verifies the R decisions against the rule, writes matching assertions alongside a temporary copy of the Blood module, and runs both the VM and native tests. It accepts no data files or case arguments. A missing compiler or disagreement stops the run. A pass covers these fixtures and row counts only. This comparison remains unverified until both toolchains run.

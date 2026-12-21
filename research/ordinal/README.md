# Ordinal evidence audit (experimental)

Does a conclusion about one prespecified pair of ordered survey items survive missing answers and a
stated allowance for miscoded records? Three base R functions answer this for latent Kendall τ:
`aw_ordinal_bounds()` for a complete count table, `aw_ordinal_audit()` for counts with a known number of
missing records and an error allowance, and `aw_ordinal_items()` for two aligned ordered factors
([`r/R/aw_ordinal_*.R`](../../r/R/)).

- [Derivation, assumptions and counterexamples](VALIDITY.md): why the target is an interval, the
  deterministic bound on pairs a miscoded record can damage, the sampling guarantee, how to read the error
  tolerance, and a selection trap.
- [Prospective validation study](NEXT-STUDY.md): the design proposed for independent review.
- Tests ([`r/tests/testthat/test-ordinal-*.R`](../../r/tests/testthat/)): the original base R checks
  (complete tables, error settings, retained subsets, invalid inputs) and 554 cases against an independent
  Python implementation ([`fixtures/ordinal-vectors.tsv`](../../r/tests/testthat/fixtures/ordinal-vectors.tsv)).

Developed on 20 and 21 December 2026 as a base R prototype and integrated into the package the same day.
The offline demonstration page, the simulation study and the Python reference implementation stay with the
project lead's records; only the reference cases above are part of this repository. The functions do not change PLS-SEM estimation or
compilation.

Status: experimental. The guarantee needs independent, identically distributed eligible records, continuous
latent margins, fixed ordered cut-offs and a pair chosen before looking at the data; the error allowance
must be justified from outside the data. No independent methods review has taken place, and no priority or
superiority is claimed.

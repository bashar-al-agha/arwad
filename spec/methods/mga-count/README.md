# The count behind the comparison of two groups

**Version 1**, 29 December 2026 · **In R:** inside `aw_estimate_pls_mga()`

## The question

Is a path of a PLS-SEM model larger in one group than in the other? The test of Henseler, Ringle and Sinkovics (2009) compares every bootstrap estimate of the first group with every one of the second.

## What goes in, and the definition

The bootstrap estimates a₁ … a_B and b₁ … b_B of the two groups and their means m₁ and m₂. The result is the number of pairs (j, i) with 2m₁ − a_j − 2m₂ + b_i > 0. Divided by B² and subtracted from 1 it is the p-value.

## The laws

| Law | Statement | Tolerance |
|---|---|---|
| MGA-1 | **The count.** The result is the number of pairs that meet the condition, counted one by one. | exact |
| MGA-2 | **Exchange.** Exchanging the groups counts the other pairs: both counts and the ties add up to B². | exact |

## The five principles

1. **Compatibility.** The p-values are those of `seminr::estimate_pls_mga()`, bit for bit.
2. **Performance.** With 10,000 samples in each group there are 100 million pairs.
3. **Verification.** None by itself. `aw_test_micom()` checks before whether the groups can be compared at all.
4. **Uncertainty.** The two groups are independent samples, so every estimate of one may be paired with every estimate of the other.
5. **Reproducibility.** The count can be repeated from the two columns of bootstrap estimates.

## The limits

In exact arithmetic ties are rare. Where the two sides of the condition differ by less than rounding, the order of the additions decides, and that order is the one of the definition above.

## Reference

Henseler, J., Ringle, C. M., & Sinkovics, R. R. (2009). The use of partial least squares path modeling in international marketing. *Advances in International Marketing*, 20, 277–319. https://doi.org/10.1108/S1474-7979(2009)0000020014

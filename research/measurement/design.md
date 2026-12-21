# Measurement robustness for prespecified score associations

Experimental scope, 17 December 2026. The estimand is the correlation between the true components of two fixed, equally weighted scores after a specified omission. Each retained score has its own true component. There is no assumption that deleting an item preserves a latent construct. Substantive comparability needs a separate content argument.

## Claim and error model

Prespecify blocks, coding, directions, pairs, an omission budget K, a minimum directed true correlation t in [0,1), reliability floors a and b in (0,1], and a maximum absolute correlation d in [0,1] between the two score errors. The floors must hold for **every** retained score. A full-scale alpha estimated from the analysis data does not supply those floors. Recode items before analysis. Mean scores use their given scales. In each pair orient the second score by the chosen direction.

Write each standardized score as its true component plus error. Assume both errors are uncorrelated with both true components. With reliabilities u and v, directed observed correlation r, true correlation q and error correlation e,

    r = q sqrt(uv) + e sqrt((1-u)(1-v)).

Under q <= t, the largest possible r is

    H(d) = max_{u in [a,1], v in [b,1]} t sqrt(uv) + d sqrt((1-u)(1-v)).

If d <= t, Cauchy-Schwarz gives H = t, attained at u = v = 1. For d > t and t > 0, an interior stationary point would require d² = t² by multiplying the two derivative equations. On u = 1 or v = 1 the maximum is t. On u = a choose v = max(b, t² a / (t² a + d² (1-a))) by aligning the two square-root vectors, and symmetrically on v = b. Take the largest of these three values. At t = 0 use d sqrt((1-a)(1-b)). Each extremum can be attained for the pair by independent true and error vectors with the indicated covariance matrices. The pairwise envelope need not be sharp for a whole questionnaire.

A directed lower limit L for r supports the claim only when L > H(d). This profiles over unknown reliabilities, which need not take their smallest possible values at the worst case. Report the first d where support is lost. Distinguish failure at d = 0, a boundary in (0,1] (equality fails), and support through d = 1. The frontier is a lower confidence statement about tolerance under the assumptions, never a measured error correlation.

For a common floor f, Cauchy-Schwarz gives H(d) = t + max(0, d - t)(1 - f), attained at equal reliabilities. For L > t and d > t the required floor is strictly above max(0, (d - L)/(d - t)). If d <= t any positive floor suffices when L > t. If L <= t no floor suffices. Every scenario shares the same H, so the smallest L governs this inversion. The result quantifies the external evidence needed to justify the claim. It cannot supply that evidence.

## Two sampling models

For iid bivariate Gaussian scores with nonsingular covariance, write g(z) = z / sqrt(1-z²). After centering and projecting the second score onto the first,

    g(R) = (g(r) U + Z) / V

for independent U ~ chi(n-1), V ~ chi(n-2), Z ~ N(0,1) and sample correlation R. With m = 2n-3, B = U²/(U²+V²) is Beta((n-1)/2,(n-2)/2), independent of U²+V². The upper tail at R = x is the expectation over B of

    F_t,m( sqrt(m) [ g(r) sqrt(B) - g(x) sqrt(1-B) ] ).

Invert this monotone tail numerically. The distribution is exact under the model. Numerical quadrature and root finding are approximate. Validate against a separate chi-mixture integral and the central t law at zero.

For iid bounded numeric scores, map both scores to [0,1] using external scale endpoints. For a pair of independent rows use differences X and Y in [-1,1], with Y directed. For candidate h >= 0 set

    W(h) = (XY - h(X²+Y²)/2) / (1+h).

If r <= h, E[XY] = 2 Cov and E[(X²+Y²)/2] = Var1 + Var2 imply E[W] <= 0 by AM-GM. W >= -1 and its derivative is -(X+Y)²/(2(1+h)²). For each fixed fraction in {1/4, 1/2, 0.9, 1}, multiply 1 + fraction W over disjoint pairs. The product has expectation at most one by independence. Average products across fractions and the first eight fixed round-robin matchings (or all if fewer). A dummy row gives one bye for odd n. Dependence between matchings is allowed. Markov's inequality bounds the chance that this average reaches 1/alpha under the null. Invert the decreasing average to obtain a conservative lower limit. If zero is unsupported, return the trivial -1. This construction is finite-sample under the stated conditions. Unequal score variances can reduce power even in large samples. Row order affects the matchings. Fix order independently of responses, never sort or try several orders. A bounded numeric response is scored as given, without estimating any underlying continuous threshold model.

## Family and audit

For each k from 0 to K, require **every** declared link to exceed t for **every** removal of at most k items in total. Enumerate removals within the two blocks of each link. Removals outside them only duplicate scenarios for that link. Keep at least two items per score. The full case set is fixed. Reject missing data, constant scores and unsupported inputs instead of dropping unfavorable scenarios.

Use alpha/(K+1) in each component limit. For a fixed budget the smallest population tolerance across its scenarios is attained by a fixed scenario chosen from the population. Overstating the minimum requires overstating that particular tolerance. Equivalently, rejection of the union null requires rejection of every component. No independence across item subsets is required. Bonferroni across the K+1 budgets covers the displayed joint frontier. Individual limits and the identity of the weakest scenario are diagnostics without simultaneous coverage. A selected pair, target, direction or reliability floor requires its own multiplicity plan. The two score analyses describe marginal associations, with no mediation, structural path or causal interpretation.

## Planned checks

Compare the analytic envelope with grid and scalar optimization, including asymmetric floors. Check Gaussian tails against independent integration, bounded evidence by small finite enumeration, cumulative frontiers against brute-force omission, coding symmetry, row-pair independence, numerical degeneracy, and unchanged RNG. Run a fixed-seed simulated contamination contrast and a bounded questionnaire example. Record failures as well as successes. No power or priority claim follows from these checks.

## Prior work and scope of contribution

- [Saccenti, Hendriks and Smilde (2020)](https://www.nature.com/articles/s41598-019-57247-4) and the [author correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733320/) discuss distortion of correlations by measurement error.
- [Flake and Fried (2020)](https://doi.org/10.1177/2515245920952393) motivate prespecification of measurement decisions.
- [Masten and Poirier (2020)](https://doi.org/10.3982/QE1288) develop inference for breakdown frontiers in a different identification problem.
- [Taraldsen, Confidence in Correlation](https://wiki.math.ntnu.no/_media/tma4285/2020h/taraldsen20confcorrrgdoi.pdf) discusses exact correlation inference.
- [Waudby-Smith and Ramdas](https://academic.oup.com/jrsssb/article/86/1/1/7043257) develop betting methods for bounded means.

The proposed combination couples exact item enumeration, an analytic reliability envelope, and two approaches to uncertainty for one interpretable claim. Independent review, a systematic prior-art check, calibration across adverse designs and validation of substantive assumptions remain open.

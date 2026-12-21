# Lower bounds for a directed latent correlation with potentially invalid indicators

Experimental specification, 17 December 2026. The question is whether a directed factor correlation exceeds a prespecified target when up to k unknown items can be arbitrary and residual correlations among the other items have absolute value at most d. The score analysis in [design.md](design.md) answers a different question. The latent analysis replaces external reliability floors with a congeneric measurement model.

## Model

Fix two disjoint blocks and an orientation before inspecting results. Reverse the direction of the second block for a negative hypothesis. Observations are iid. For a fixed, unknown set of valid items, each centered and scaled valid item satisfies

    X_i = a_i F_g + e_i,    0 < a_i <= 1,    Var(F_g) = 1.

Both factors are uncorrelated with every valid error. The oriented factor correlation is q. All valid residual correlations, within and across blocks, have absolute value at most d. Thus residual covariances have magnitude at most d when item variances are at most one. This outer bound ignores tighter loading-dependent restrictions. Each valid item measures only its designated factor. Invalid items may have arbitrary dependence with valid items. Software input requirements still apply to all columns.

For Gaussian inference use population standard deviations as scale units, so pairwise moments are correlations. Only valid pairs require nonsingular bivariate normality. For bounded inference rescale each item to [0,1] with fixed external endpoints, then multiply centered values by two. The moments become four times the covariance of normalized responses. This bounds variance by one and treats ordinal responses as numeric scores. It does not posit latent normal thresholds for ordinal categories.

## Sampling bounds

For p items use one-sided error alpha / choose(p, 2) on every pair. Use lower limits L across blocks and upper limits U within blocks. Flipping a sign turns an upper limit into a lower-limit problem. The Gaussian option uses the Pearson inversion in [design.md](design.md). Degenerate Gaussian sample pairs receive uninformative limits. No inference about the invalid pairs is required.

For normalized bounded items let W be the product of two item differences between independent rows, with the desired sign. Then -1 <= W <= 1 and E W is half the signed scaled moment. Under moment <= h each factor

    1 + b (W - h/2) / (1 + h/2)

is positive with expectation at most one for b in {0.1, 0.25, 0.5, 0.75, 0.95}. Products over disjoint pairs retain that bound. The geometric mean of products over every maximum matching cannot exceed their arithmetic mean. Its log equals floor(n/2) times the mean log factor over all unordered row pairs by symmetry, including odd sample sizes. Average the five geometric means and invert against the reciprocal of the pair error level using Markov's inequality. Each factor decreases in h. Computing from cell frequencies gives the same result for any row order. This is a conservative finite-sample construction, building on [bounded-mean betting](https://academic.oup.com/jrsssb/article/86/1/1/7043257).

## Eliminate the loadings

For a proposed valid subset, retain positive cross-block bounds l_jk = L_jk - d and within-block upper bounds u_ij = min(1, U_ij + d), with u_ii = 1. If any positive cross bound exists, q must be positive. Then

    l_jk <= q a_j a_k,       a_i a_j <= u_ij.

For each pair i,k in opposite blocks and each j in i's block (including i), divide the two inequalities to obtain l_jk/u_ij <= q a_k/a_i. Multiply around a closed walk. The loading ratios cancel, giving a lower bound for q equal to the geometric mean of the edge ratios. The strongest such bound is the exponential of the maximum cycle mean for edge weights

    w_ik = max_j [ log(l_jk) - log(u_ij) ].

Missing edges have weight minus infinity. Every closed walk decomposes into simple cycles, so paths of lengths through the number of vertices suffice. Dynamic programming keeps the maximum sum for each start, endpoint and length. The reported witness gives the edges and the actual numerator and denominator of each ratio. Diagonal denominators include the direct cross-item lower limit as a special case.

This solves the relaxed log-linear program. Write s_i = log(a_i) and z = log(q). Each positive cross bound imposes s_j + s_k >= log(l_jk) - z. Each within bound imposes s_i + s_j <= log(u_ij), including 2s_i <= 0. Introduce signed vertices with potentials s_i and -s_i. A within inequality gives an edge from +i to -j of weight -log(u_ij), and a cross inequality gives an edge from -j to +k of weight log(l_jk) - z. Include both index orders. Potential differences must dominate edge weights. A positive cycle precludes feasibility. In its absence, longest distances from a zero-weight super-source give feasible potentials. Reversing vertex signs and negating potentials preserves the inequalities, so averaging both assignments enforces antisymmetry. Contracting successive within and cross edges yields w_ik - z. This proves the cycle criterion for the relaxation. Full residual covariance constraints and positive semidefiniteness can tighten the answer.

A nonpositive within upper bound contradicts positive loadings. A cycle requiring q above one also contradicts the model. Such candidates are flagged individually. If every candidate conflicts, the result is indeterminate. If no cross bound is positive, the conservative lower limit is -1.

## Unknown invalid items and coverage

Enumerate all possible invalid sets of size at most k and take the smallest limit among compatible candidates. For the true invalid set S, simultaneous coverage of all valid pairs has probability at least 1 - alpha by Bonferroni. On this event the true subset cannot conflict, and its bound is at most q. Every budget k >= |S| includes that subset. The claim thus holds jointly for all budgets that cover the actual corruption and all d at least as large as the actual allowed residual dependence. No correction over cycles or subsets is needed after simultaneous pair coverage. Budgets below the actual corruption have no guarantee. The witness is evidence for a bound, never an item diagnosis. Changing the blocks, direction or scale endpoints after seeing data invalidates the prespecification.

## Related methods and falsification

- [HTMT2](https://doi.org/10.1108/IMDS-02-2021-0082) uses geometric means to estimate a congeneric factor correlation. Its loading cancellation is a direct precedent. The proposed calculation instead optimizes a one-sided bound across available inequalities and unknown invalid sets.
- [Union confidence intervals with invalid instruments](https://academic.oup.com/biometrics/article/78/1/24/7459999) motivate protection against an unknown valid subset in a different problem.
- [SEMsens](https://pmc.ncbi.nlm.nih.gov/articles/PMC8908408/) investigates external misspecification of structural models. This experiment addresses the measurement model of two factors.
- [Karp's cycle mean characterization](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1977/ERL-m-77-47.pdf) establishes the graph optimization background. The implementation enumerates lengths by dynamic programming.

Planned checks include a separate linear program, population moments with unequal loadings, arbitrary contamination, conflicting limits, small exhaustive matching averages, direction and order invariance, and Gaussian and questionnaire demonstrations. The combination needs independent review and a systematic prior-art search. A weak lower bound can be entirely uninformative.

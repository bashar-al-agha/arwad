# Robustness of a standardized three-factor path decomposition

Experimental specification, 17 December 2026. This analysis asks whether a signed direct or indirect association survives unknown invalid items and correlated measurement errors. It describes a population linear projection. Interpreting any parameter as a causal effect would require additional assumptions and a suitable design.

## Measurement assumptions

Use the congeneric model in [the two-factor specification](latent-design.md) for three designated factors X, M and Y. Prespecify the item keys, assignments, scale endpoints, maximum number of invalid items and absolute residual correlation limit d. A valid indicator loads positively on its own standardized factor only, with an error orthogonal to all three factors. All valid error correlations have magnitude at most d. Arbitrarily dependent invalid items are allowed up to the stated budget. Data rows are iid. Missing values require an explicit analysis decision outside this procedure.

For p items, place one lower and one upper bound on each pair moment using alpha / (2 choose(p, 2)) per tail. Gaussian pairs use exact-distribution Pearson inversion with numerical quadrature. Bounded ratings use four times the covariance of normalized responses with the all-matchings betting limit. No latent continuous thresholds are estimated for ordered responses. Item variances are at most one in those units. Adding and subtracting d therefore covers the unknown residual covariance. This relaxation can be conservative.

## Two-sided factor bounds

Write a_i for a positive loading. On the simultaneous coverage event, each valid within-block pair constrains a_i a_j to [L_ij, U_ij], and each valid cross pair constrains q a_j a_k to [L_jk, U_jk]. Limits here include the residual allowance. The two-factor cycle argument supplies a lower bound for q from positive cross lower limits and within upper limits. Negating cross intervals supplies an upper bound by the same argument applied to -q.

There is additional information in the opposite inequalities. If q is positive, any nonpositive cross upper bound rules out that sign. Otherwise each positive within lower bound gives

    q <= (U_jk / L_ij) (a_i / a_k).

Products around a cycle eliminate the loadings. Maximize the mean of log(L_ij) minus log(U_jk) along closed walks, then exponentiate its negative to bound q above. Missing positive within limits remove the corresponding edges. Use the same argument on negated cross moments to bound q below. Intersect all these bounds with [-1,1]. This is an outer interval. It does not exhaust all joint constraints on the errors.

For unit vectors with correlations r and s to a common third vector, their angular separation lies between the absolute difference of their angles and the smaller of their angle sum and its supplement to 2 pi. Apply this restriction to each of the three correlation intervals. Empty intersections indicate incompatible constraints. Retaining the rectangular product of the projected intervals can still include impossible triples, which widens the resulting ranges.

## Path estimands and optimization

Let a = cor(X,M), t = cor(X,Y), u = cor(M,Y). For absolute a below one the standardized regression of Y on X and M gives

    first = a
    mediator = (u - a t) / (1 - a²)
    direct = (t - a u) / (1 - a²)
    indirect = a (u - a t) / (1 - a²)
    total = t = direct + indirect.

For fixed a, each estimand is affine in t and u, so its extrema over their rectangle occur at corners. For each corner the remaining function is (p + q a + r a²) / (1 - a²). Its derivative has numerator q + 2(p+r)a + q a². Evaluate both endpoints and every stationary point in the interval. Optimize the indirect product directly so the same a enters both factors. Adding separately selected interval endpoints need not recover the total. If the interval for a reaches numerical singularity at either sign, return unbounded ranges for the three adjusted quantities. This is a warning about identification, not evidence of a large coefficient.

## Joint protection

For each proposed invalid set, remove the same items in all three pairs. Never combine a favorable exclusion for one pair with a different exclusion for another. Keep the outer envelope of the compatible ranges for at most k invalid items, together with the candidate responsible for each endpoint. When every candidate conflicts, report indeterminate results. A compatible candidate need not satisfy every model constraint. A positive or negative conclusion requires that the whole envelope exclude zero with that sign.

By Bonferroni, all valid item-pair limits cover jointly with probability at least 1 - alpha. The actual invalid set is then a compatible candidate whenever its size is covered by the budget and the residual allowance is correct. Its three correlations survive every relaxation above, so the resulting intervals cover all five parameters jointly over such budgets. The statement is conditional on the specified model and a nonsingular population regression. Increasing the budget can only preserve or widen an existing envelope. The endpoint exclusions are sensitivity diagnostics, not tests of item validity.

## Position in the literature

[Measurement error and omitted confounders in mediation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8351460/) and [ConMed](https://pubmed.ncbi.nlm.nih.gov/37166933/) establish sensitivity analysis for mediation as prior work. The proposed development targets the measurement assumptions behind a three-factor linear decomposition. It does not address omitted structural confounders. Priority, general calibration and comparative performance need independent study.

Independent checks will compare the analytic extrema with numerical optimization, check exact population recoveries and signed examples, and verify the effect of contamination and near-singularity. A simulation and a public questionnaire illustration will record both informative and uninformative results.

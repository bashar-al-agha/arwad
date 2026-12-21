# What survives missing answers and incorrect records?

## Reading the result

The target is the population Kendall τ between two underlying continuous variables. The researcher specifies a threshold h on that scale. For one pair of items, the audit asks whether a conclusion would survive a stated allowance for missing answers and miscoded records. It gives a sufficient guarantee under the assumptions below. It cannot discover how many records were miscoded.

| Diagnosis | Meaning at the stated confidence level and error allowance |
|---|---|
| Above | Every compatible population τ exceeds h. |
| Below | Every compatible population τ is less than h. |
| Ambiguous | Even perfect knowledge of the clean population table permits τ on either side of h. |
| Inconclusive | None of those three claims has been established. |

Ambiguity concerns alternative latent distributions that give the same clean ordinal probabilities. It does not mean two true effects coexist. Inconclusive results can arise from sampling uncertainty, data quality, coarse measurement or conservatism of the bound.

## Assumptions that matter

1. Start with a fixed sample of n ≥ 2 independent, identically distributed records. For each, a clean pair of ratings exists. Each underlying variable has a continuous marginal distribution. Its rating uses the same fixed ordered cutpoints for everyone. The joint distribution may be singular.
2. The analyst knows the number of sampled records with one or both answers missing. Count each such record once. Discard any remaining partial answer for this analysis. Missingness can depend arbitrarily on the clean sample. The frame must include the missing records. An unknown number of people outside the frame is beyond this guarantee.
3. Among the r records with both answers present, at most k recorded pairs differ from their clean categories. One or both answers may be wrong in each affected record. The locations and replacements may depend on the sample. Replacements preserve sample size and refer to distinct sampled units. A miscoded record is a person, not a contingency-table cell.
4. The analyst fixes the pair, population, coding, confidence level and sampling plan in advance. The result is for an unweighted iid sample, with no adjustment for clusters, repeated measures, optional stopping, data-driven cutpoints or selecting the most favorable pair. Independent confirmation or appropriate simultaneous inference is needed when searching designs or items.

Mistakes in the number of sampled units, unknown eligibility, or systematic changes in how the scale works require a different model. A fixed count k bounds errors in this sample. A population error rate alone does not ensure that bound.

## Why the target is an interval

For two independent clean records let c and d be the probabilities of strict concordance and strict discordance. Both ratings must differ for either event. Every other pair ties on at least one rating. A strict order persists on the underlying scale. Assigning each latent tie resolution the least or most favorable sign gives the population range

    I = [2c − 1, 1 − 2d].

Both endpoints are attainable. On two unit axes give each row and column an interval equal to its marginal probability. Subdivide every row interval in increasing column order and every column interval in increasing row order, using the cell probabilities as lengths. Draw a cell by its probability. Place a common uniform fractional position inside its two pieces. This yields continuous uniform margins and resolves every tied pair as concordant almost surely. Reversing both subdivision orders and using complementary positions resolves every tie as discordant. Mixtures preserve the entire clean table and continuous margins. Kendall τ varies continuously with mixture weight, so every intermediate value is feasible. Requiring a joint density may make the endpoints limits.

The interval for a **known clean population table** is sharp. The audit below generally gives conservative bounds for the unknown table and the unknown clean sample. The target differs from tie-adjusted τ-b, a Pearson correlation, a causal effect and a structural model coefficient.

## A deterministic bound on damaged pairs

Write M = n(n−1)/2 for all sample pairs, Q = r(r−1)/2 for pairs of retained records. Work separately with each of the four binary events C, D, non-C and non-D. A pair tied on either item is both non-C and non-D. For event E, form an undirected graph on the r retained records. An observed edge means the pair satisfies E. Write T for the observed edge count and s₁ ≥ … ≥ sᵣ for the sorted degrees.

Any observed edge between two correctly recorded units survives in the clean sample. At most

    B(k) = Q − (r−k)(r−k−1)/2

retained pairs touch the k potentially incorrect records. A second bound on damaged E edges is the sum of their degrees, at most the k largest degrees. This sum can count an edge twice. Thus for each event a guaranteed count is

    G(E,k) = max(0, T − min(B(k), s₁ + … + sₖ)).

The empty sum is zero. Compute each event separately. For non-C use T = Q − C and the degrees r−1 minus the observed C degree, sorted again in decreasing order. Use the analogous calculation for non-D. Each cell's degree repeats according to its count, so weighted sorting suffices. With fewer than two retained records every G is zero.

No pair involving a missing record contributes guaranteed evidence for any of the four events. In particular, **never use 1 − G(C,k)/M as a lower bound for non-C**. That expression is an upper bound. For every admissible clean sample simultaneously,

    G(E,k)/M ≤ U(E),

where U(E) is the clean all-pairs fraction. The denominator is M even for the complementary events. The reported sample envelope [2G(C,k)/M − 1, 1 − 2G(D,k)/M] encloses all compatible untied sample τ values. It has no population confidence interpretation by itself.

### How much is lost by the bound?

Consider recorded pairs (1,2), (2,3), (3,4), (4,5), (5,1). The first four form a concordant clique and the fifth is isolated. C = 6. With k = 1, the degree bound guarantees three edges where B alone guarantees two. With k = 2 it guarantees zero, even though two of the first four must remain correct and therefore at least one edge survives. Replacing the first two records by (5,1) attains one. This gap shows why losing a certificate does not prove that a claim can be reversed.

## Why sampling uncertainty stays controlled

Let m = floor(n/2), α = 1 − confidence, and p the clean population probability of one event E. Uniformly permute the clean sample and take the first m disjoint consecutive pairs. Conditional on the sample, their average has expectation U(E). Unconditionally those m indicators are independent Bernoulli(p). Jensen's inequality applied conditionally gives, for λ > 0,

    E exp(λ m U(E)) ≤ (1 − p + p exp(λ))^m.

Optimizing the exponential tail bound gives Pr[U(E) ≥ x] ≤ exp(−m D(x || p)) for x > p, with binary relative entropy

    D(x || p) = x log(x/p) + (1−x) log((1−x)/(1−p)).

Use natural logarithms and the continuous boundary conventions. Let l(0) = 0. For x > 0, l(x) is the lower solution in (0,x) to m D(x || l(x)) = log(4/α), including l(1) = (α/4)^(1/m). This lower limit increases with x because D increases in x and decreases in p for p < x. Inverting the tail bound yields Pr[l(U(E)) > p] ≤ α/4. The boundary probabilities p = 0 and p = 1 are immediate.

By a union bound all four clean limits hold together with probability at least 1 − α. Write L(E) = l(G(E,k)/M). On the same event, monotonicity gives L(E) ≤ l(U(E)) ≤ p for every event. This step uses the original iid sample once. It needs no iid assumption on the selectively retained records. The number of independent pairs in the concentration argument is m, never M.

    Outer = [2L(C) − 1, 1 − 2L(D)]
    Inner = [1 − 2L(non-C), 2L(non-D) − 1]

Then Inner ⊆ I ⊆ Outer simultaneously. A reversed inner interval is empty. Report above or below only for strict outer exclusion. Report ambiguity only for strict inner straddling. Equality alone is insufficient. The proof uses real arithmetic. Floating-point comparisons extremely close to a decision boundary deserve a higher-precision check.

## Reading the error tolerance

For fixed recorded data and missing count, G decreases or stays constant as k rises. The outer interval expands and the inner interval shrinks. A certified finding can become inconclusive. It cannot change into a different certified finding. The largest k preserving the decisive k = 0 diagnosis is a sufficient tolerance. A value of zero means the baseline alone passed. An inconclusive baseline has no tolerance value.

All valid k and thresholds for this single table share the same four clean inequalities. Scanning the tolerance curve needs no extra multiplicity correction. On that event, if the actual number of incorrect records is within the displayed tolerance, the associated claim is valid. The data do not establish this premise. Do not choose a small allowance just to preserve a finding. Support the allowance with external checks, or report the full sensitivity result as conditional. If a separate estimated error bound can itself fail, account for that uncertainty in the total error budget.

## A selection trap

Let U be uniform on [0,1]. Set V = 0.75 + U for U ≤ 0.25 and V = 1 − U otherwise. Both margins are uniform. Record twenty equal-width categories per axis. Retain only respondents with U ≤ 0.25.

Among retained records, five equally likely cells increase together. The conditional strict concordance probability is 0.80 and the conditional range is [0.60, 1]. For the complete population, c = 0.05 and d = 0.90, giving [−0.90, −0.80]. The actual latent τ is −0.875. With enough observations complete-case analysis confidently points the wrong way for the original target. Including the missing count leaves too little guaranteed pair evidence to establish a direction here. Such abstention protects against a false claim without estimating the missing answers.

## Background

The continuous completion argument relates to [Carley’s work on subcopula extensions](https://doi.org/10.1081/STA-120017218). The disjoint-pair argument follows [Hoeffding’s concentration approach for U-statistics](https://doi.org/10.1080/01621459.1963.10500830). These references concern the foundations. The specific audit procedure above is a research implementation and has no claim of priority or external peer review.

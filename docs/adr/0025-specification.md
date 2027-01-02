# ADR-0025: Arwad owns the statistical specification

**Status:** Accepted, 29 December 2026, decision of the project lead · **Specifications:** [`spec/`](../../spec/) · **Checks:** [`verify/`](../../verify/), [`scripts/spec.R`](../../scripts/spec.R)

## Context

Until now another package was the measure of each engine: an engine was right when it gave the numbers of `seminr`, `plm` or `metafor` ([ADR-0004](0004-numerical-equivalence-gate.md)). That made Arwad trustworthy quickly, but it has three limits.

- **Where the reference is wrong or silent, so is Arwad.** `arima()` reported a likelihood that is not the one of its own coefficients for 16 of 245 models, and for 47 it stopped below the maximum ([ADR-0020](0020-arima.md)). `glm.fit()` says nothing about many data sets for which no finite estimate exists (below).
- **The definition of a method was the code.** What `aw_garch()` calculates was stated completely only by its R functions. Who wanted to check it had to read them.
- **Every new technology would be compared with the last one.** Goose is compared with GNU R. A version for the browser would be compared with Goose, and an error of the first could pass through all.

## Decision

1. **Arwad owns the statistical specification. R, Goose and Blood are implementation technologies underneath it.** Every method gets a specification in [`spec/methods/`](../../spec/methods/): the question it answers, what goes in, what comes out, the definition of the result, the laws that hold for every data set, reference cases with their results, and the limits. It is written for people, and its laws and cases are also read by programs.
2. **A change of a method starts in its specification.** Then the implementations follow. A specification has a version.
3. **A law can be checked from the data and the result alone.** It does not say how to calculate. "No coefficient is more than 0.00001 of its standard error away from the maximum" is a law; "Newton's method takes at most 25 steps" is not. So one law examines every implementation, and also the reference packages.
4. **Every law has a number and at least one test with this number.** [`scripts/spec.R`](../../scripts/spec.R) stops the build when a law has no test or a test names a law that does not exist.
5. **Five principles** decide what belongs into Arwad. Every specification says what each of them means for its method.

| Principle | What it says | What Arwad has today | What it does not have yet |
|---|---|---|---|
| **Compatibility** | Preserve researchers' existing R workflows | It is an R package. The PLS-SEM functions return the objects of `seminr`, `aw_glm_fit()` the numbers of `glm.fit()`, bit for bit, and what the compiler cannot do runs in GNU R ([ADR-0005](0005-guarded-native-execution.md)) | A runtime of its own (Phase 4) |
| **Performance** | Accelerate computationally intensive statistics | 16 compiled engines that come with the package, measured in the [benchmark report](../../bench/phase2/REPORT.md) | Several processor cores for all of them, the browser |
| **Verification** | Detect supported categories of statistical mistakes | A coefficient that has no estimate (`aw_glm_check()`, [specification](../../spec/methods/glm/)), losses of different cases compared as if they were the same ([ADR-0026](0026-checked-cvpat.md)), two models predicted from different random folds ([ADR-0027](0027-same-folds.md)), tests that fail with few clusters ([ADR-0018](0018-few-units.md)), conclusions that depend on the choice of the model ([ADR-0019](0019-panel-robustness.md)), a change dated wrongly ([ADR-0021](0021-interrupted-time-series.md)), models that do not fit ([ADR-0022](0022-garch.md)), limits that do not hold with few studies ([ADR-0023](0023-meta-analysis.md)), the wrong measurement model and groups that cannot be compared in PLS-SEM ([ADR-0011](0011-cta-pls.md), [ADR-0009](0009-micom-and-mga.md)) | One list of the supported categories, and the same form of answer for all |
| **Uncertainty** | Preserve statistical dependence throughout calculations | Resampling draws whole cases, clusters or studies and estimates the whole model again, so that one row holds estimates that belong together; several effects of one study keep their correlation ([ADR-0023](0023-meta-analysis.md)); the likelihood of a series is the exact one of all its values together ([ADR-0020](0020-arima.md)) | Numbers that carry their dependence with them, so that a difference, a ratio or a product of two estimates gets its right limits by itself |
| **Reproducibility** | Make scientific conclusions independently inspectable | R's random numbers for the same seed, versions with a DOI, a proof of every DEA score from the data ([ADR-0016](0016-dea.md)) | A record of an analysis that another program can check without Arwad |

## Where the reference breaks a law

Compatibility and the specification can disagree. Then a function that promises the numbers of another package keeps them, and Arwad says that they break a law and offers what the specification demands. It never changes the numbers silently, and it never hides the difference.

## Blood

[Blood](https://github.com/anomalyco/blood) (MIT) is a new systems language without a garbage collector that compiles to native programs and to WebAssembly. Property tests with shrinking (a failure is reduced to the smallest data set that still fails) and model checking are part of its libraries. It was released in December 2026, and its authors call it pre-alpha and not ready for production. So it comes into Arwad step by step, where it helps most and where a mistake of the young compiler cannot reach a user's result:

| Step | What Blood does | When |
|---|---|---|
| 1 | Checks the laws of the specifications on random data, calling the same engines as R does | Now |
| 2 | A checker as a program of its own: it reads data and a result and says which laws hold, without R and without Arwad's engines, on the desktop and in the browser | When three methods that estimate something have their laws |
| 3 | A second, independent implementation of chosen methods, compared with the first on random data | When a release is no longer called pre-alpha |
| 4 | A native back end beside Goose, and a candidate for the runtime without GNU R (Phase 4) | By an ADR of its own, after step 3 |

In step 1 the checks are written without any code of the engines: their own Cholesky factorisation, their own deviance. The engines are those of the installed package ([`scripts/flat.R`](../../scripts/flat.R) gives them plain C functions), so what is checked is the machine code that a user on Linux gets. The version of Blood is fixed with its SHA-256. Blood runs on GitHub's machines only; users never need it.

[ADR-0002](0002-goose-native-backend.md) stays: Goose is the back end of the compiler. [ADR-0004](0004-numerical-equivalence-gate.md) stays as the test of the first principle.

## First results

The first specification, [generalised linear models](../../spec/methods/glm/), has ten laws. What they and the [experiments](../../research/glm/) showed until 2 January 2027:

- **A comparison with other software would have called wrong numbers right.** For 313 of 3,994 small random data sets no finite estimates exist. `glm()` reported coefficients of up to 49 for them, without a warning for 138. `aw_glm_check()` finds all of them, with a proof.
- **The usual test does not hold for such data.** With two equal groups and no difference between them, the comparison with the chi-squared distribution finds one in up to 8.5% of the studies, only from data with a group without variation; the p-values of GLM-10 do so in at most 3.7%.
- **The experiments found a mistake in Arwad itself.** In 7 of 4,000 simulated studies the first version of the engine behind these p-values stopped with an error. The cause was a wrong step where a coefficient is held far from its estimate, and there some of its results were wrong too. The tests had compared it with `glm.fit()` at moderate values only. It was never in the main version or in a package that arwad.dev offers.
- **The repair had a mistake as well, and only a second look at the definition showed it.** One of 1,500 data sets got p = 1 instead of 0.019. The check of the repair had taken the smallest deviance that any version found as the right one, so that it could not see a value that is too small. Now every smallest deviance is proved from both sides: it can be reached, and the totals of the data allow no smaller one (GLM-10).
- **An interval contradicted its own p-value.** With equal groups, an outcome and its mirror image are equally likely if there is no difference, so the edge of the interval can be zero itself. The search stopped just short of it: for 12 of 12 against 9 of 12, zero had a p-value of 0.07 and was outside the 95% interval all the same. That made the interval wrong in up to 7.5% of the studies with 12 cases per group, and this rate is how it was found. Now the two agree about zero for every data set, and the true difference lies outside in at most 5.6%.

## Consequences

- A new method takes longer: the specification, the laws and the cases come before the code. In return every implementation that follows, in the browser or without GNU R, is examined by what is there already.
- An engine is compared with its definition and not with its last version or with another program alone. Extreme inputs belong into the laws, because that is where implementations break, and so do ties and zeros.
- The build checks that laws and tests belong together ([`scripts/spec.R`](../../scripts/spec.R)). Whether a text is right is still a matter for people.
- Arwad depends on a young language only for checks. If Blood changes or ends, the laws stay, and another language can check them.
- Nothing changes for users: no other tool, no other package, the same functions.

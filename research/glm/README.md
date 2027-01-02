# Logistic and Poisson regression without estimates: experiments

What happens when a coefficient has no finite estimate, and whether the answers of `aw_glm_check()`
([`r/R/glm-check.R`](../../r/R/glm-check.R)) hold, for its [specification](../../spec/methods/glm/) and
[ADR-0025](../../docs/adr/0025-specification.md).

- [`separation.R`](separation.R) makes all tables below. Output: [`separation.log`](separation.log). It needs the package
  `lpSolve` and runs in about five minutes on four cores of a GitHub machine:
  `Rscript research/glm/separation.R > research/glm/separation.log`, from the repository root.

## 1. How often does this happen, and does anybody say so?

3,994 random data sets with 6 to 40 cases and 1 to 3 predictors. For 313 of them no finite estimates exist. `glm()` gave
no warning for 138 of these and reported coefficients between 5.9 and 49. `aw_glm_check()` and linear
programming agreed on every data set and every coefficient.

## 2. False findings

Two groups of n cases without a difference, and a test at 5%. The table has the largest share of all studies in which each test
finds a difference from data with one group without variation, over all shares of events from 0.5% to 50%. All outcomes are
counted, so there is no simulation error.

| Cases per group | Chi-squared distribution | Fisher's exact test | `aw_glm_check()` |
|---:|---:|---:|---:|
| 8 | 6.8% | 0.7% | 2.3% |
| 12 | 7.5% | 1.0% | 2.9% |
| 20 | 8.1% | 1.3% | 3.3% |
| 40 | 8.5% | 0.7% | 3.7% |

## 3. The limit

The largest share of all studies in which the true difference lies outside the 95% interval of `aw_glm_check()`, over shares of
1% to 99% in the first group and log odds ratios from -6 to 6 in steps of 0.05:

| Cases per group | Outside |
|---:|---:|
| 8 | 4.7% |
| 12 | 5.1% |
| 20 | 5.3% |
| 40 | 5.6% |

These are shares of all studies, not of those with a group without variation. In a study in which such a group is very unlikely,
the interval is wrong whenever it happens, as with every test.

p and the interval never contradict each other about a difference of zero, in all 304 outcomes that leave one of the groups
without variation. In the first version they did for eight outcomes, and the largest share was 7.5%
([ADR-0025](../../docs/adr/0025-specification.md#first-results)).

## 4. With a second predictor

Two groups without a difference and the age, which matters; 4,000 simulated studies for each size:

| Cases per group | Studies in which the group has no finite coefficient | p < 0.05, `aw_glm_check()` | p < 0.05, chi-squared |
|---:|---:|---:|---:|
| 12 | 1,155 (29%) | 3.6% | 9.2% |
| 20 | 440 (11%) | 3.8% | 6.0% |

The first run of this part stopped with an error and led to a mistake in Arwad's own engine
([ADR-0025](../../docs/adr/0025-specification.md#first-results)).

The laws of the specification are checked in [`verify/`](../../verify/), and the agreement with complete counts in the unit
tests, [`test-glm-check.R`](../../r/tests/testthat/test-glm-check.R).

# Phase 2 engines: compiled bootstraps of OLS, GLM, PLS-SEM and panel models and of DEA scores

**Date:** 27 October 2026 (PLS-SEM figures re-measured 28 October 2026, version 0.0.0.9013; formative constructs, §3b, version 0.0.0.9014; reflective constructs, §3c, 29 October 2026, version 0.1.0.9001 against seminr 2.6.0; moderation, §3d, 2 November 2026, version 0.1.0.9004 against seminr 2.6.0; PLSpredict, §3e, 3 November 2026, version 0.1.0.9006, re-measured 24 November 2026, version 0.1.0.9008, against seminr 2.6.0; CVPAT, §3f, 24 November 2026, version 0.1.0.9008 against seminrExtras 1.0.4; DEA, §3g, 23 December 2026, version 0.2.0.9000 against Benchmarking 0.33; panel models, §3h, 23 December 2026, version 0.2.0.9000 against plm 2.6-7) · **Status:** preliminary, single laptop (the Phase 0 machine) · **Raw data:** [`ols_boot_timing.csv`](ols_boot_timing.csv), [`glm_boot_timing.csv`](glm_boot_timing.csv), [`pls_boot_timing.csv`](pls_boot_timing.csv), [`pls_modeB_timing.csv`](pls_modeB_timing.csv), [`pls_plsc_timing.csv`](pls_plsc_timing.csv), [`pls_moderation_timing.csv`](pls_moderation_timing.csv), [`pls_moderation_rounds.csv`](pls_moderation_rounds.csv), [`pls_predict_rounds.csv`](pls_predict_rounds.csv), [`pls_cvpat_rounds.csv`](pls_cvpat_rounds.csv), [`pls_cvpat_split.csv`](pls_cvpat_split.csv), [`dea_boot_rounds.csv`](dea_boot_rounds.csv), [`panel_boot_rounds.csv`](panel_boot_rounds.csv) · **Scripts:** [`ols_boot_bench.R`](ols_boot_bench.R), [`glm_boot_bench.R`](glm_boot_bench.R), [`pls_boot_bench.R`](pls_boot_bench.R), [`pls_modeB_bench.R`](pls_modeB_bench.R), [`pls_plsc_bench.R`](pls_plsc_bench.R), [`pls_moderation_bench.R`](pls_moderation_bench.R), [`pls_moderation_rounds.R`](pls_moderation_rounds.R), [`pls_predict_rounds.R`](pls_predict_rounds.R), [`pls_cvpat_rounds.R`](pls_cvpat_rounds.R), [`pls_cvpat_split.R`](pls_cvpat_split.R), [`dea_boot_rounds.R`](dea_boot_rounds.R)

## Summary

`arwad::aw_boot_ols()` runs a case-resampling bootstrap of least-squares coefficients as native code. Each replicate draws rows with R's own `sample.int()` stream and fits them with R's own LINPACK QR (`dqrls`, the routine behind `.lm.fit()` and `lm()`), so the result is **bit-identical** to R running the same bootstrap with the same seed. For 2,000 replicates of a 200 by 5 design it took **60.5 ms**: **43.7 times faster** than the `lm()` loop most researchers write, and **1.9 times faster** than the fastest hand-optimised R loop.

`arwad::aw_glm_fit()` and `arwad::aw_boot_glm()` do the same for generalised linear models: iteratively reweighted least squares for binomial (logit), Poisson (log) and Gaussian (identity) models. For 1,000 replicates of a logistic regression on a 200 by 5 design, `aw_boot_glm()` took **382.4 ms**: **10.8 times faster** than a `glm()` loop and **3.25 times faster** than a `glm.fit()` loop, with **identical coefficients** to both.

`arwad::aw_boot_pls()` is a compiled replacement for `seminr::bootstrap_model()`, the reference implementation of the PLS-SEM bootstrap in R. It re-estimates a model on case resamples with the PLS path algorithm (Mode A and Mode B composites, and reflective constructs by consistent PLS; path weighting scheme) and returns the same `boot_seminr_model` object, so `summary()` works on it unchanged. Path coefficients, total effects, loadings and weights are **bit-identical** to seminr's; HTMT ratios agree to within four units in the last place (about three in four values identical). For **10,000 resamples** of the seven-construct ECSI model, the number the Primer recommends, it took **12.5 s on four cores** against **241.4 s** for seminr on the same four cores (seminr's fastest of three runs): **19.3 times faster**; on a single core it took **27.3 s** (**8.8 times faster** than seminr on four). For 1,000 resamples on one core it took **2.46 s**: 10.2 times faster than seminr on four cores and 18.7 times faster than seminr on one core. With every construct reflective (consistent PLS, §3c), 10,000 resamples of the same model took **20.0 s on four cores** against **169.8 s** for seminr 2.6.0: **8.5 times faster**, with identical arrays and the same resamples left out. With a two-stage interaction term (moderation, §3d), 10,000 resamples of the Primer's moderation model took **57.6 s on four cores** against **390.1 s** for seminr 2.6.0 (its fastest of three rounds): **6.8 times faster**, with identical arrays; every resample is estimated twice, so the gain is smaller.

`arwad::aw_predict_pls()` (§3e) is a compiled replacement for `seminr::predict_pls()`, PLSpredict: it draws the same folds, estimates every training set with the same engine and returns seminr's result **bit for bit**. With the protocol's 10 folds and 10 repetitions on the Primer's extended corporate reputation model it took **0.48 s** on one core against **5.87 s** for seminr (its fastest run, sequential): **12.2 times faster**. Leave-one-out cross-validation of the same model took **1.83 s** against **12.78 s** for seminr on four cores (its fastest): **7.0 times faster**. `arwad::aw_assess_cvpat()` (§3f), the cross-validated predictive ability test (CVPAT), returns the tables of `seminrExtras::assess_cvpat()` bit for bit, t-values and p-values included; with the same settings and 2,000 bootstrap resamples it took **1.18 s** against **10.02 s**: **8.5 times faster**.

`arwad::aw_boot_dea()` (§3g) is a compiled replacement for `Benchmarking::dea.boot()`, the smoothed bootstrap of data envelopment analysis (DEA). With 2,000 replicates it took **4.31 s** for 100 units on one core against **34.94 s** (its fastest run): **8.1 times faster**; for 50 units 14.9 times and for 200 units 9.4 times. Both draw the same random numbers and solve the same linear programs, and their scores agree within 1e-9, apart from 150 of 2,100,000 that differ by up to 7.4e-8.

`arwad::aw_boot_panel()` (§3h) resamples the units of a panel. 1,000 resamples of a random-effects model with 100 units took **42 ms** on one core against **40.0 s** for a loop over `plm::plm()`, and of a fixed-effects model **19 ms** against **10.5 s**. Most of the gain is the method, which works on sums over each unit instead of its rows; against a hand-written loop over `.lm.fit()`, the fixed-effects bootstrap is **5.7 times faster**. The estimates agree with `plm()`'s on every resample within 1e-9.

## 1. OLS bootstrap: what was measured

Design: n = 200 rows, k = 5 columns (intercept and four standard-normal predictors), B = 2,000 replicates. Every contender starts from `set.seed(1)`; times are medians of `bench::mark()` (3 to 10 iterations), garbage collections included. R code is byte-compiled (`compiler::cmpfun`).

| Contender | What it is | Median (ms) | `aw_boot_ols()` is |
|---|---|---|---|
| `aw_boot_ols()` | the compiled engine | 60.5 | — |
| `.lm.fit` loop | `.lm.fit(X[idx, , drop = FALSE], y[idx])$coefficients` per replicate: the fastest idiomatic R | 115.5 | 1.9× faster |
| same algorithm in R | the engine's own kernel run by GNU R | 449.9 | 7.4× faster |
| `lm()` loop | `coef(lm(y ~ ., data = d[idx, ]))` per replicate: what most users write | 2,645.0 | 43.7× faster |

Equivalence: the engine's 2,000 by 5 coefficient matrix is identical (`identical(..., num.eq = FALSE)`) to both the same algorithm in R and the `.lm.fit` loop. The first call, in a fresh cache, took 7.0 s (one-off setup plus building the unit); later calls and sessions reuse the native unit.

## 2. GLM bootstrap: what was measured

Design: n = 200 rows, k = 5 columns (intercept and four standard-normal predictors), a 0/1 outcome drawn from a logistic model (coefficients −0.3, 0.8, −0.5, 0.4, 0.2), B = 1,000 replicates. Same protocol as §1.

| Contender | What it is | Median (ms) | `aw_boot_glm()` is |
|---|---|---|---|
| `aw_boot_glm()` | the compiled engine | 382.4 | — |
| `glm.fit` loop | `glm.fit(X[idx, , drop = FALSE], y[idx], family = binomial())$coefficients` per replicate: the fastest idiomatic R | 1,241.0 | 3.25× faster |
| `glm()` loop | `coef(glm(y ~ ., data = d[idx, ], family = binomial))` per replicate: what most users write | 4,123.0 | 10.8× faster |
| same algorithm in R | the engine's own kernel run by GNU R | 4,695.0 | 12.3× faster |

Equivalence: the engine's 1,000 by 5 coefficient matrix is identical to all three R contenders; no replicate produced a warning. The first call, in a fresh cache, took 12.9 s.

## 3. PLS-SEM bootstrap: what was measured

Design: the European Customer Satisfaction Index model (Tenenhaus et al., 2005) on seminr's `mobi` data: 7 constructs, 24 indicators, 12 paths, n = 250; path weighting scheme, Mode A composites, seminr's defaults (`maxIt` = 300, stop criterion 1e-7); seed 123. seminr distributes resamples over a cluster of R processes, one per logical core by default (4 on this laptop: 2 cores, 4 threads); `aw_boot_pls()` runs in one process unless given `cores`. The 1,000-resample times are medians of `bench::mark()` (3 runs), the 10,000-resample times come from three rounds (below).

| Contender | Resamples | Time | `aw_boot_pls()` on 1 core is |
|---|---|---|---|
| `aw_boot_pls()` | 1,000 | 2,457 ms | — |
| `aw_boot_pls(cores = 4)` | 1,000 | 2,296 ms | 0.93 of its time |
| `bootstrap_model()`, all cores | 1,000 | 25,160 ms | 10.24× faster |
| `bootstrap_model(cores = 1)` | 1,000 | 45,870 ms | 18.67× faster |
| same algorithm in R | 1,000 | 37,210 ms | 15.15× faster |

Ten thousand resamples, three rounds of the same comparison on the same laptop (identical results in every round):

| Round | `bootstrap_model()`, 4 cores | `aw_boot_pls()`, 1 core | `aw_boot_pls(cores = 4)` |
|---|---|---|---|
| 1 | 309.7 s | 27.3 s | 12.5 s |
| 2 | 241.5 s | 27.7 s | 12.2 s |
| 3 | 241.4 s | 24.5 s | 13.3 s |
| median | 241.5 s | 27.3 s | 12.5 s |

seminr's time varies on this laptop (212 to 655 s over eight runs on 27 and 28 October; 241 to 310 s in this one), Arwad's much less. The headline ratios are therefore conservative: seminr's **fastest** run against Arwad's **median**: on the same four cores 241.4 / 12.5 = **19.3 times faster**, from a single core 241.4 / 27.3 = **8.8 times faster**. seminr ran evenly this time, so its median gives the same ratios.

Equivalence: the arrays of path coefficients, total effects, loadings and weights are identical (`identical(..., num.eq = FALSE)`) to seminr's with all cores and with one core, at 1,000 and at 10,000 resamples, and for any number of Arwad workers. Of the HTMT values, 75.1% are identical and the largest relative difference is 4.4e-16. The first call, in a fresh cache, took 27.7 s (one-off setup, building the engine, and the 1,000 resamples; 17.2 s in the previous run).

History: the first compiled version (27 October) took 4,584 ms for 1,000 resamples and 41.3 s for 10,000 on one core. Profiling showed half of each resample in correlations computed pair by pair (HTMT) and in cross-loadings, each recomputing column means; computing them as one covariance matrix and one correlation matrix (compiled `cov(X, Y)` and `cor(X, Y)`) cut the engine's time per resample from 5.15 to 2.85 ms, with identical results. That version (0.0.0.9012) measured 3,483 ms for 1,000 resamples (44,570 ms for seminr on one core: 12.80× faster) and, for 10,000, 15.3 s on four cores and 32.8 s on one core against seminr's fastest run of 239.9 s: 15.7 times faster and 7.3 times faster. A second profile then put 80% of a resample in the PLS iterations, where every `cov()` and `cor()` of two columns recomputed both means although the indicators do not change between iterations; the compiler now keeps each column's mean and standard deviation until the matrix is written again ([ADR-0006](../../docs/adr/0006-pls-sem-engine.md), amendment), which took 1,000 resamples from 2.86 to 2.06 s in a direct comparison of the two versions, with identical results, and gives the table above. Parallel workers add little at 1,000 resamples (starting them costs about as much as they save) and halve the time at 10,000 on this two-core laptop.

Other systems: every CI run times 100 resamples of the same model on each system ([`pls_quick.R`](pls_quick.R), posted to the run's summary). Version 0.0.0.9013, on GitHub's runners (the first results, with version 0.0.0.9011, were 0.36, 0.38 and 0.28 s):

| System | `aw_boot_pls()` | `bootstrap_model(cores = 1)` | Same algorithm in R |
|---|---|---|---|
| Linux x86-64 | 0.16 s | 1.39 s (8.9× slower) | 2.07 s (13.2× slower) |
| macOS arm64 | 0.21 s | 0.76 s (3.6× slower) | 1.39 s (6.6× slower) |
| Windows x86-64 | 0.21 s | 1.63 s (7.8× slower) | 2.10 s (10.0× slower) |

Every run was native (no fallback to GNU R) and identical to seminr. Three cautions: these machines run seminr faster than the laptop of the table above, so against seminr the gain there is 3.6 to 8.9 times; 100 resamples is a short run, in which fixed costs weigh more than at 1,000 or 10,000; and on 64-bit ARM the compiled `cov()` and `cor()` call R's own routine for every pair of columns (see the spec), so the kept column statistics save nothing there, which is why macOS gains least. Against the same algorithm in R, which measures what compilation itself adds, the gain is 6.6 to 13.2 times.

### 3b. Formative constructs: the Primer's extended corporate reputation model

Design: the extended corporate reputation model of Hair, Hult, Ringle and Sarstedt's *Primer* on seminr's `corp_rep_data`: 8 constructs, 31 indicators, 13 paths, n = 344; the four drivers QUAL, PERF, CSOR and ATTR are formative (Mode B), the other constructs Mode A composites (CUSA a single item); path weighting scheme, `maxIt` = 3,000 as the Primer recommends, stop criterion 1e-7, seed 123. Version 0.0.0.9014, the same laptop, 28 October 2026 ([`pls_modeB_bench.R`](pls_modeB_bench.R), [`pls_modeB_timing.csv`](pls_modeB_timing.csv)). The 1,000-resample times are medians of three runs; the 10,000-resample times come from one round, seminr first.

| Contender | Resamples | Time | `aw_boot_pls()` on 1 core is |
|---|---|---|---|
| `aw_boot_pls()` | 1,000 | 5,012 ms | — |
| `aw_boot_pls(cores = 4)` | 1,000 | 4,210 ms | 0.84 of its time |
| `bootstrap_model()`, all cores | 1,000 | 38,810 ms | 7.74× faster |
| `bootstrap_model(cores = 1)` | 1,000 | 77,240 ms | 15.41× faster |
| `aw_boot_pls()` | 10,000 | 52.2 s | — |
| `aw_boot_pls(cores = 4)` | 10,000 | 25.7 s | 0.49 of its time |
| `bootstrap_model()`, all cores | 10,000 | 370.1 s | 7.09× faster |

At 10,000 resamples on the same four cores, 370.1 / 25.7 = **14.4 times faster**; from one core, **7.1 times faster** than seminr on four. This is a single round, against three in §3, and seminr's time varies on this laptop, so these figures stand beside the headline of §3 rather than replacing it. A resample of this model takes the engine about 5 ms against about 2.5 ms for the ECSI model: the sample is larger (344 cases against 250), there are 31 indicators against 24, and each formative construct adds the inverse of its indicator correlations (once per resample) and a small matrix product (once per iteration).

Equivalence: the arrays of path coefficients, total effects, loadings and weights are identical to seminr's with all cores and with one core, at 1,000 and at 10,000 resamples. HTMT, counted in units in the last place over the 28,000 values of 1,000 resamples: 70.9% identical, 23.8% one unit apart, 5.2% two, 27 values three units and one value four units apart (largest relative difference 4.9e-16). The same count for the ECSI model of §3 gives 75.1% identical and at most three units apart; until this measurement the documentation said "within two units", which was too tight (corrected in [ADR-0006](../../docs/adr/0006-pls-sem-engine.md)). The first call, in a fresh cache, took 24.1 s.

### 3c. Reflective constructs: consistent PLS on the full ECSI model

Design: the ECSI model of §3 with all seven constructs `reflective()`, which seminr estimates by consistent PLS (PLSc): 7 constructs, 24 indicators (Complaints a single item), 12 paths, n = 250; path weighting scheme, `maxIt` = 3,000 as the Primer recommends (`bootstrap_model()` estimates the resamples with its default 300, and so does the engine; [ADR-0006](../../docs/adr/0006-pls-sem-engine.md)), stop criterion 1e-7, seed 123. Version 0.1.0.9001 against **seminr 2.6.0**, the current CRAN release (§1 to §3b used 2.5.0), the same laptop, 29 October 2026 ([`pls_plsc_bench.R`](pls_plsc_bench.R), [`pls_plsc_timing.csv`](pls_plsc_timing.csv)). The 1,000-resample times are medians of three runs; the 10,000-resample times come from one round, seminr first.

| Contender | Resamples | Time | `aw_boot_pls()` on 1 core is |
|---|---|---|---|
| `aw_boot_pls()` | 1,000 | 2,905 ms | — |
| `aw_boot_pls(cores = 4)` | 1,000 | 3,309 ms | 1.14 of its time |
| `bootstrap_model()`, all cores | 1,000 | 18,340 ms | 6.31× faster |
| `bootstrap_model(cores = 1)` | 1,000 | 44,520 ms | 15.33× faster |
| `aw_boot_pls()` | 10,000 | 26.1 s | — |
| `aw_boot_pls(cores = 4)` | 10,000 | 20.0 s | 0.77 of its time |
| `bootstrap_model()`, all cores | 10,000 | 169.8 s | 6.51× faster |

At 10,000 resamples on the same four cores, 169.8 / 20.0 = **8.5 times faster**; from one core, **6.5 times faster** than seminr on four. This is a single round, as in §3b, and seminr's time varies on this laptop, so these figures stand beside the headline of §3 rather than replacing it. At 1,000 resamples four worker processes cost more to start than they save (3.3 s against 2.9 s on one core); at 10,000 they pay off. Consistent PLS costs the engine about a fifth more than Mode A on the same model: 2,905 ms per 1,000 resamples against 2,457 ms in §3 (the reliability of each construct, path regressions on the corrected correlations, and the admissibility checks).

Resamples left out: seminr 2.6.0 kept 370 of 1,000 and 3,679 of 10,000 resamples. It leaves out every resample whose consistent-PLS solution is undefined or inadmissible (a rho_A or a reflective loading above one, among other checks; §6), and this model, with a single-item construct and seven corrected blocks, fails them often. Both programs estimate every resample, so both times include the ones left out; the engine leaves out the same resamples.

Equivalence: the arrays of path coefficients, total effects, loadings and weights, and the number of resamples kept, are identical to seminr's with all cores and with one core at 1,000 resamples, and at 10,000. HTMT, counted in units in the last place over the 7,770 values of the 370 kept resamples: 74.5% identical, 20.3% one unit apart, 5.1% two, 9 values three units apart (largest relative difference 4.2e-16). The first call, in a fresh cache, took 44.4 s: the kernel, with consistent PLS and its checks, is the largest function Arwad compiles so far.

### 3d. Moderation: a two-stage interaction term in the Primer's corporate reputation model

Design: the moderation model of Hair, Hult, Ringle and Sarstedt's *Primer* on seminr's `corp_rep_data`: the extended corporate reputation model of §3b (QUAL, PERF, CSOR and ATTR formative (Mode B); COMP, LIKE, CUSA (a single item) and CUSL Mode A composites) with switching costs (SC, four indicators, a Mode A composite) and the interaction term CUSA*SC, so that switching costs moderate the effect of CUSA on CUSL. The term is built by the two-stage approach, seminr's default and the one the Primer recommends: 10 constructs counting the term, 35 indicators and the term's product indicator, 15 paths, n = 344; path weighting scheme, `maxIt` = 3,000 as the Primer recommends (`bootstrap_model()` estimates the resamples with its default 300, and so does the engine), stop criterion 1e-7, seed 123. Both programs estimate every resample twice: first the model without the term and its path (always with `maxIt` = 300 and stop criterion 1e-7), whose scores of CUSA and SC give the term's indicator as their product, then the full model ([ADR-0006](../../docs/adr/0006-pls-sem-engine.md), amendment "two-stage interaction terms"). Version 0.1.0.9004 against seminr 2.6.0, the same laptop, 2 November 2026: 1,000 resamples from [`pls_moderation_bench.R`](pls_moderation_bench.R) ([`pls_moderation_timing.csv`](pls_moderation_timing.csv)), medians of `bench::mark()` (3 runs); 10,000 resamples from [`pls_moderation_rounds.R`](pls_moderation_rounds.R) ([`pls_moderation_rounds.csv`](pls_moderation_rounds.csv)), three rounds, seminr first in each, with R's memory freed between runs.

| Contender | Resamples | Time | `aw_boot_pls()` on 1 core is |
|---|---|---|---|
| `aw_boot_pls()` | 1,000 | 12,630 ms | — |
| `aw_boot_pls(cores = 4)` | 1,000 | 8,045 ms | 0.64 of its time |
| `bootstrap_model()`, all cores | 1,000 | 40,840 ms | 3.23× faster |
| `bootstrap_model(cores = 1)` | 1,000 | 107,300 ms | 8.49× faster |

Ten thousand resamples, three rounds of the same comparison (identical arrays in every run):

| Round | `bootstrap_model()`, 4 cores | `aw_boot_pls()`, 1 core | `aw_boot_pls(cores = 4)` |
|---|---|---|---|
| 1 | 390.1 s | 122.0 s | 57.6 s |
| 2 | 390.6 s | 122.9 s | 58.6 s |
| 3 | 394.3 s | 122.0 s | 57.5 s |
| median | 390.6 s | 122.0 s | 57.6 s |

As in §3, seminr's **fastest** round against Arwad's **median**: on the same four cores 390.1 / 57.6 = **6.8 times faster**, from a single core 390.1 / 122.0 = **3.2 times faster**. The rounds agree within 2% (seminr's within 1.1%), so seminr's median gives the same ratios.

The gain is smaller than for the extended model alone (§3b, 14.4 times). One resample takes the engine about 12.6 ms on one core, against about 5.0 ms in §3b (same data, n = 344): every resample is estimated twice, and the model has SC's four indicators and the product besides. seminr's time per resample on one core grows less, from 77.2 to 107.3 ms, so core for core the engine is 8.5 times faster at 1,000 resamples, against 15.4 times in §3b. Since version 0.1.0.9004 the first stage computes only the weights, which are all the second stage uses; an A/B run of the same compiled kernel put the saving at 9% of a resample ([ADR-0006](../../docs/adr/0006-pls-sem-engine.md), amendment "two-stage interaction terms"). Four worker processes took 0.64 of the one-core time at 1,000 resamples and 0.47 at 10,000 (0.84 and 0.49 in §3b).

Equivalence: the arrays of path coefficients, total effects, loadings and weights, and the number of resamples, are identical to seminr's with all cores and with one core at 1,000 resamples, and at 10,000 in each of the three rounds. HTMT, counted in units in the last place over the 45,000 values of the 1,000 resamples (45 construct pairs each): 73.3% identical, 21.9% one unit apart, 4.7% two, 32 values three units and one value four units apart (largest relative difference 4.9e-16). The tests, with three resamples per model, had shown at most two units for models with interaction terms, and the first documentation of interaction terms said "within two units"; it now gives the bound the tests check, four units, as for every other model ([ADR-0006](../../docs/adr/0006-pls-sem-engine.md), amendment "two-stage interaction terms", and NEWS). The first call, in a fresh cache, took 83.0 s (55.3 s in the run of version 0.1.0.9003).

History: this section first appeared on 2 November 2026 with a single round of version 0.1.0.9003: 97.7 s on four cores and 126.0 s on one core for 10,000 resamples, against 386.9 s for seminr, 4.0 and 3.1 times faster (1,000 resamples: 12,360 ms on one core and 8,097 ms on four, against 39,130 and 101,600 ms for seminr). In that round the four workers took 0.78 of the one-core time, against 0.47 in the rounds above; the single round of version 0.1.0.9004 in `pls_moderation_bench.R` went the other way (57.5 s on four cores, 143.9 s on one core, against 397.3 s for seminr). The change of version 0.1.0.9004 saves about 9% of a resample; the rest of the difference is the variation of single rounds on this laptop, which is why the 10,000-resample figures now come from three rounds. A first run of the benchmark, on 29 October 2026, overlapped other work on the laptop (220.8 s on one core for 10,000 resamples); its figures, more favourable to Arwad (5.9 times on four cores, with seminr at 521.0 s), were not used.

### 3e. PLSpredict: cross-validated prediction of the Primer's extended corporate reputation model

Design: `aw_predict_pls()` against `seminr::predict_pls()` ([ADR-0008](../../docs/adr/0008-pls-predict.md)) on the Primer's extended corporate reputation model of §3b (QUAL, PERF, CSOR and ATTR formative (Mode B); COMP, LIKE, CUSA (a single item) and CUSL Mode A composites; 31 indicators, n = 344, `maxIt` = 3,000), with the settings of the project lead's PLS-SEM protocol: earliest antecedents, 10 folds and 10 repetitions, that is 100 training sets of 309 or 310 cases; and leave-one-out cross-validation, 344 training sets of 343 cases. Both programs estimate every training set with the model's `maxIt` and stop criterion and predict the ten indicators of COMP, LIKE, CUSA and CUSL, with the PLS model and with the linear-model benchmark. Version 0.1.0.9008 (the code of commit `01e5e90`, whose training sets skip HTMT and total effects) against seminr 2.6.0, the same laptop, 24 November 2026, from [`pls_predict_rounds.R`](pls_predict_rounds.R) ([`pls_predict_rounds.csv`](pls_predict_rounds.csv)): three rounds, seminr first in each, sequentially (`cores = NULL`, its default) and on all four cores; Arwad on one core and on four; the seed set to 123 before every call, so every run uses the same folds; R's memory freed between runs. The run started once all processes together had used less than 30% of one core for 20 seconds, with the processor's turbo enabled (§7).

| Design, round | `predict_pls()` | `predict_pls(cores = 4)` | `aw_predict_pls()` | `aw_predict_pls(cores = 4)` |
|---|---|---|---|---|
| 10 folds × 10 repetitions, 1 | 5.87 s | 9.80 s | 0.48 s | 3.70 s |
| 10 folds × 10 repetitions, 2 | 5.92 s | 9.28 s | 0.50 s | 3.49 s |
| 10 folds × 10 repetitions, 3 | 6.20 s | 9.46 s | 0.48 s | 3.70 s |
| 10 folds × 10 repetitions, median | 5.92 s | 9.46 s | 0.48 s | 3.70 s |
| leave-one-out, 1 | 20.18 s | 12.86 s | 1.83 s | 2.94 s |
| leave-one-out, 2 | 20.24 s | 13.00 s | 1.95 s | 2.94 s |
| leave-one-out, 3 | 20.30 s | 12.78 s | 1.83 s | 3.05 s |
| leave-one-out, median | 20.24 s | 12.86 s | 1.83 s | 2.94 s |

As in §3, seminr's **fastest** run against Arwad's **median**. Ten folds and ten repetitions: seminr is fastest on one core, 5.87 / 0.48 = **12.2 times faster**. Leave-one-out: seminr is fastest on four cores, 12.78 / 1.83 = **7.0 times faster**; core for core, 20.18 / 1.83 = 11.0 times. A training set costs Arwad about 4.8 ms (k-fold) and 5.3 ms (leave-one-out), seminr about 59 ms.

The rounds agree within 7% (Arwad's leave-one-out, 1.83 to 1.95 s; the median counts). The one-core runs took 22 to 33% less time than in the run of 3 November, and the four-core runs, dominated by starting worker processes, between 11% less and 2% more. That run measured version 0.1.0.9006 (the code of commit `97a2da5`), was not gated on the background load and did not record the processor's state: seminr 7.70 s and 12.49 s, Arwad 0.67 s and 2.73 s, that is 11.5 and 4.6 times. A run of 2 November measured the code before the changes of 3 November (commit `cbe4e6b`, whose products rounded differently from seminr's under OpenBLAS; [ADR-0008](../../docs/adr/0008-pls-predict.md), amendment): 0.65 s and 2.46 s, that is 11.9 and 5.4 times. Two further runs on 3 November, while other programs used the laptop, slowed both programs by up to 80% in single rounds, and a run on 23 November, with the power plan holding the processor at its base clock and the background load near the limit, took 1.8 to 2.4 times as long for both programs; none of these is used.

On four cores Arwad is slower than on one: starting four R worker processes on Windows takes about 3 s, more than its whole one-core run. seminr's parallel k-fold run is slower than its sequential one for the same reason, while for leave-one-out its four workers cut its time by more than a third. `aw_predict_pls()` uses one core unless asked (`cores = NULL`), the right setting at these sizes. A profile of the k-fold run (3 November) put about three-fifths of Arwad's time in the compiled estimation of the training sets and the rest in R: predicting the held-out and training cases (about 15%), the benchmark regressions (about 10%) and bookkeeping. Averaging the repetitions, which took 0.12 s per call with `apply()`, is now compiled and costs nothing measurable. Since version 0.1.0.9008 the training sets no longer compute HTMT and total effects, which prediction does not use, as the first stage of a two-stage model already did (§3d); an informal interleaved comparison during development put the saving at about 5% of the time spent estimating the training sets (0.64 s against 0.67 s for 100 of them), and so less of the whole run.

Equivalence: every Arwad result, on one core and on four, is identical to seminr's of the same round with `identical(num.eq = FALSE)`: predictions, residuals, composite predictions, row and column names. seminr's parallel results are identical to its sequential ones.

### 3f. CVPAT: the cross-validated predictive ability test on the same model

Design: `aw_assess_cvpat()` against `seminrExtras::assess_cvpat()` ([ADR-0008](../../docs/adr/0008-pls-predict.md), amendment of 13 November 2026) on the model of §3e, with the settings of the project lead's protocol: earliest antecedents, 10 folds and 10 repetitions; 2,000 bootstrap resamples and seed 123, both defaults of `seminrExtras`; two-sided tests. Both programs predict the ten indicators of COMP, LIKE, CUSA and CUSL in the same 100 training sets, compare the PLS model's losses with those of the linear-model and indicator-average benchmarks for each construct and overall, and bootstrap the ten loss differences for their t-tests. Version 0.1.0.9008 (commit `01e5e90`) against `seminrExtras` 1.0.4 with seminr 2.6.0, the same laptop and conditions as §3e, 24 November 2026, from [`pls_cvpat_rounds.R`](pls_cvpat_rounds.R) ([`pls_cvpat_rounds.csv`](pls_cvpat_rounds.csv)): three rounds, `seminrExtras` first in each, sequentially (`cores = NULL`, its default) and on all four cores; Arwad on one core and on four; R's memory freed between runs. Before the timed runs the script checks that Arwad estimates this model natively, rather than handing the call to `seminrExtras`, and that its compiled bootstrap never falls back to GNU R. The compiled units are built once per session, before the timed runs, and are not included (the bootstrap unit took 1.1 s).

| Round | `assess_cvpat()` | `assess_cvpat(cores = 4)` | `aw_assess_cvpat()` | `aw_assess_cvpat(cores = 4)` |
|---|---|---|---|---|
| 1 | 10.02 s | 13.42 s | 1.19 s | 4.31 s |
| 2 | 10.22 s | 14.23 s | 1.18 s | 4.37 s |
| 3 | 10.22 s | 14.18 s | 1.17 s | 4.29 s |
| median | 10.22 s | 14.18 s | 1.18 s | 4.31 s |

`seminrExtras` is fastest on one core: 10.02 / 1.18 = **8.5 times faster**. The one-core rounds agree within 2%, the four-core rounds of `seminrExtras` within 6%.

The gain is smaller than for PLSpredict (12.2 times, §3e) because of the bootstrap. For each of its 2,000 replicates, `seminrExtras` draws two resamples of the 344 cases and uses the second, so the ten tests take about 13.8 million draws from R's random-number stream; Arwad reproduces them draw by draw, which keeps the t-values and p-values identical. In a separate split of Arwad's time ([`pls_cvpat_split.R`](pls_cvpat_split.R), [`pls_cvpat_split.csv`](pls_cvpat_split.csv), medians of five runs at base clock, so shares only), the bootstrap took about two-thirds and the cross-validation one-third. On four cores both programs are slower than on one, for the reason given in §3e.

Equivalence: every Arwad result, on one core and on four, is identical to the sequential `seminrExtras` result of the same round with `identical(num.eq = FALSE)`: both tables (against the linear model and against the indicator average) with their attributes, losses, differences, t-values and p-values. The parallel `seminrExtras` results are identical to its sequential ones.

### 3g. DEA: the smoothed bootstrap of efficiency scores

Design: `aw_boot_dea()` against `Benchmarking::dea.boot()`, the smoothed bootstrap of Simar and Wilson (1998) ([ADR-0016](../../docs/adr/0016-dea.md)): 2,000 replicates, variable returns to scale, input orientation, on simulated data of 50 units (2 inputs, 1 output), 100 units and 200 units (3 inputs, 2 outputs). Every unit is scored in every replicate, so an analysis solves 100,000, 200,000 or 400,000 linear programs. Version 0.2.0.9000 against `Benchmarking` 0.33 with `lpSolveAPI` 5.5.2.0.17.15, 23 December 2026, from [`dea_boot_rounds.R`](dea_boot_rounds.R) ([`dea_boot_rounds.csv`](dea_boot_rounds.csv)): three rounds, `Benchmarking` first in each, the same seed for both, R's memory freed between runs. `dea.boot()` runs on one core; Arwad ran on one core and on all four logical cores. Two rules for extreme amounts and the search for slacks, which the bootstrap does not use, were changed after these runs: on these data the scores stay the same, bit for bit, and so does the run time. The engine is built once per computer, before the timed runs, and is not included (the first call in a fresh cache took 33.5 s).

| Units | Round | `dea.boot()` | `aw_boot_dea()` | `aw_boot_dea(cores = 4)` |
|---|---|---|---|---|
| 50 | 1 | 10.90 s | 0.73 s | 3.42 s |
| 50 | 2 | 11.16 s | 0.72 s | 3.41 s |
| 50 | 3 | 16.65 s | 0.81 s | 7.11 s |
| 100 | 1 | 35.00 s | 4.31 s | 5.23 s |
| 100 | 2 | 34.94 s | 4.22 s | 5.24 s |
| 100 | 3 | 38.77 s | 4.59 s | 5.39 s |
| 200 | 1 | 113.43 s | 11.76 s | 8.92 s |
| 200 | 2 | 116.11 s | 13.87 s | 11.83 s |
| 200 | 3 | 113.95 s | 12.09 s | 9.05 s |
| 50 | median | 11.16 s | 0.73 s | 3.42 s |
| 100 | median | 35.00 s | 4.31 s | 5.24 s |
| 200 | median | 113.95 s | 12.09 s | 9.05 s |

`Benchmarking`'s fastest run against Arwad's median, one core each: 10.90 / 0.73 = **14.9 times faster** for 50 units, 34.94 / 4.31 = **8.1 times** for 100 and 113.43 / 12.09 = **9.4 times** for 200. Four processes paid off for 200 units only, 9.05 s against 12.09 s on one core: starting them takes about two and a half seconds on this two-core laptop. `Benchmarking`'s times are its fastest of three, so the ratios are conservative.

The method accounts for much of the gain: each program starts from the optimal basis of another unit, which leaves about 2 simplex steps instead of 18, and each step prices all reference units with one matrix product.

Equivalence: of the 2,100,000 replicate scores of the nine pairs of runs, 2,099,850 agree within 1e-9; the largest relative difference is 7.4e-8, and the bias-corrected scores agree within 3.3e-11. Solved in exact fractions, the 50 scores of one round that differ by more show Arwad within 4.4e-16 of the exact value and `Benchmarking` within 7.4e-08, its solver's rounding ([`dea_boot_differences.R`](dea_boot_differences.R), [`dea_boot_differences.csv`](dea_boot_differences.csv)). The state of the random-number generator after the call is identical in every pair, and Arwad's replicates are identical on one and on four cores.

### 3h. Panel models: the bootstrap over units

Design: `aw_boot_panel()` against a loop over `plm::plm()` on the rows of the drawn units, which is what users write, for fixed effects, random effects (Swamy and Arora) and two-way fixed effects ([ADR-0017](../../docs/adr/0017-panel-models.md)): 1,000 resamples each, on simulated unbalanced panels of 100 units (800 rows) and 500 units (4,000 rows) over 10 periods with four regressors. Two more contenders separate what the method gains from what compiling gains. The *QR loop* is the fastest plain way for fixed effects: deviations from the units' means, computed once, then `.lm.fit()` on the drawn rows. The *kernel in GNU R* is Arwad's own function with its kernel left uncompiled. Version 0.2.0.9000 against `plm` 2.6-7, 23 December 2026, one core, from [`panel_boot_rounds.R`](panel_boot_rounds.R) ([`panel_boot_rounds.csv`](panel_boot_rounds.csv)): three rounds, `plm` first in each, the same seed for all, R's memory freed between runs. The QR loop and Arwad finish in fractions of a second, so each of their times is the median of ten calls. The two kernels are built once per computer, before the timed runs, and are not included (23.5 s and 4.2 s in a fresh cache); jobs that GNU R finishes in about five seconds run there and need no kernel.

| Units | Model | Round | `plm()` loop | QR loop | Kernel in GNU R | `aw_boot_panel()` |
|---|---|---|---|---|---|---|
| 100 | fixed effects | 1 | 12.05 s | 0.111 s | 0.085 s | 0.019 s |
| 100 | fixed effects | 2 | 10.46 s | 0.109 s | 0.078 s | 0.018 s |
| 100 | fixed effects | 3 | 11.64 s | 0.116 s | 0.086 s | 0.020 s |
| 100 | random effects | 1 | 40.53 s |  | 0.469 s | 0.042 s |
| 100 | random effects | 2 | 40.04 s |  | 0.347 s | 0.042 s |
| 100 | random effects | 3 | 42.87 s |  | 0.366 s | 0.045 s |
| 100 | two-way fixed effects | 1 | 17.90 s |  | 4.575 s | 0.107 s |
| 100 | two-way fixed effects | 2 | 18.07 s |  | 4.475 s | 0.110 s |
| 100 | two-way fixed effects | 3 | 17.36 s |  | 4.765 s | 0.114 s |
| 500 | fixed effects | 1 | 26.63 s | 0.501 s |  | 0.075 s |
| 500 | fixed effects | 2 | 23.20 s | 0.458 s |  | 0.070 s |
| 500 | fixed effects | 3 | 25.51 s | 0.479 s |  | 0.074 s |
| 500 | random effects | 1 | 79.36 s |  |  | 0.188 s |
| 500 | random effects | 2 | 83.85 s |  |  | 0.173 s |
| 500 | random effects | 3 | 80.87 s |  |  | 0.183 s |
| 500 | two-way fixed effects | 1 | 35.09 s |  |  | 0.522 s |
| 500 | two-way fixed effects | 2 | 29.62 s |  |  | 0.526 s |
| 500 | two-way fixed effects | 3 | 32.93 s |  |  | 0.523 s |

| Units | Model | `plm()` loop, fastest | QR loop, fastest | Kernel in GNU R, fastest | `aw_boot_panel()`, median |
|---|---|---|---|---|---|
| 100 | fixed effects | 10.46 s | 0.109 s | 0.078 s | 0.019 s |
| 100 | random effects | 40.04 s |  | 0.347 s | 0.042 s |
| 100 | two-way fixed effects | 17.36 s |  | 4.475 s | 0.110 s |
| 500 | fixed effects | 23.20 s | 0.458 s |  | 0.074 s |
| 500 | random effects | 79.36 s |  |  | 0.183 s |
| 500 | two-way fixed effects | 29.62 s |  |  | 0.523 s |

`plm`'s fastest run against Arwad's median: **545 times faster** for fixed effects, **944 times** for random effects and **158 times** for two-way fixed effects with 100 units; 315, 433 and 57 times with 500 units.

Most of this is not the compiler. A loop over `plm()` spends its time on data handling, and the bootstrap needs only sums over each unit, which are computed once, instead of its rows. The same method run by GNU R takes 0.08 s, 0.35 s and 4.5 s for 100 units; compiling makes that 4.1, 8.2 and 41 times faster. Against the hand-written QR loop, the gain for fixed effects is 5.7 times with 100 units and 6.2 times with 500. For random effects there is no equally simple loop, because every resample needs its own variance components.

Equivalence: in all 18 pairs of runs the coefficients of every resample agree with `plm()`'s within 1.6e-10 (relative), and the state of the random-number generator after the call is identical.

## 4. Validation (Phase 2 rule: at least 50 datasets)

[`r/tests/testthat/test-engines.R`](../../r/tests/testthat/test-engines.R), run in CI on Linux, macOS and Windows. The designs are 30 numeric data frames of R's `datasets` package (response = first numeric column, design = intercept plus the other numeric columns) and 25 seeded synthetic designs (n from 15 to 1,000, k from 2 to 6, predictor scales from 0.1 to 100).

- `.lm.fit()` compiled is bit-identical to R's on all 55 designs. Rank-deficient designs run natively and are pivoted exactly as R pivots them.
- `aw_boot_ols()` equals the same bootstrap run in R, bit for bit, on 50 designs.
- `aw_glm_fit()` equals `glm.fit()` on 55 designs for each family (binomial: the response plus seeded noise, split at the median; Poisson: the response shifted and rounded to counts; Gaussian: as is): the same coefficients, deviance, iteration count and warnings, bit for bit. In the local run, 163 of the 165 fits ran natively; the other two are fits for which `glm.fit()` warns, and they are handed to `glm.fit()` itself.
- `aw_boot_glm()` equals the same `glm.fit()` loop in R on 50 designs, with the same warnings and the same final random-number state. Replicates for which `glm.fit()` warns are refitted by `glm.fit()` from the same resample.
- `colMeans()`, `cov()` and `cor()`, compiled for the PLS-SEM engine, equal R's on 300 random cases per run, including data offset by 1e8, and so do `cov()` and `cor()` of matrix columns with kept column statistics when the matrices change between calls (40 cases).
- PLS-SEM: 125 models (54 until 28 October 2026, session 4, when Mode B was added; 80 until session 6, when consistent PLS was added): 14 on seminr's own datasets (the ECSI model in four variants, among them `maxIt` = 3,000 as the Primer recommends; the corporate reputation models of the Primer, simple and extended; a second corporate reputation sample; the influencer model; with formative (Mode B) constructs, the Primer's extended corporate reputation model with its four formative drivers and two ECSI variants; with `reflective()` constructs, which seminr estimates by consistent PLS, the ECSI model with four and with all seven constructs reflective (Complaints a single indicator), the full ECSI model with four reflective constructs next to three Mode A composites, and the Primer's extended model with reflective outcomes and formative drivers) and 111 seeded synthetic models (46 with Mode A composites: 2 to 7 constructs, 1 to 6 indicators, n from 40 to 800, Likert-type and rescaled data, shuffled construct and path orders; 23 of them again with their odd-numbered multi-indicator constructs in Mode B; and 42 with reflective constructs: 15 with every construct reflective, 15 with their odd-numbered constructs reflective next to Mode A composites, 12 Mode B models with their other constructs reflective). All 125 are in the native subset, 46 of them with reflective constructs and 39 with Mode B constructs. On every one the compiled estimate equals `estimate_pls()`: weights, the full loading matrix (signed zeros included), path coefficients, iteration count and final weight change. `aw_boot_pls()` equals `bootstrap_model()` on all 125: the bootstrap arrays and their descriptive tables bit for bit, HTMT within four units in the last place, and the resamples seminr leaves out are left out in the same way: those for which consistent PLS is undefined and, from seminr 2.6.0 on, those whose solution is inadmissible (a 30-resample test checks a model with 4 such resamples under seminr 2.5.0 and 27 under 2.6.0; a separate run of the 46 models with reflective constructs at 100 resamples each kept the same 2,922 of 4,600 resamples as seminr 2.6.0, [ADR-0006](../../docs/adr/0006-pls-sem-engine.md), amendment "seminr 2.6.0"). The tests run against seminr 2.6.0 on Linux, macOS and Windows and against 2.5.0 on Linux. Two further tests check that models estimated with other `maxIt` and `stopCriterion` values are bootstrapped with seminr's defaults, as `bootstrap_model()` does, and that a bootstrap with fewer than two usable resamples ends as seminr ends it. `summary()` gives identical tables of paths, weights, loadings and total effects, and the caller's random-number state is left as seminr leaves it. The test also checks that every call ran as native code (no fallback to GNU R).
- PLS-SEM with two-stage interaction terms (moderation; since 29 October 2026, version 0.1.0.9003): 34 more models, 159 PLS-SEM models in all. They are the Primer's corporate reputation model with switching costs moderating CUSA → CUSL (§3d); ECSI variants with the term first, between or after the constructs, with two terms, a Mode B iv, an endogenous iv, a term into a mediator, a quadratic term, and other `maxIt` and stop criteria; and 24 seeded synthetic models with an interaction effect in the data, some with Mode B constructs and some with Likert-type data. All 34 run natively. On every one the compiled estimate equals `estimate_pls()` (weights, loadings, paths, iteration count and final weight change), the bootstrap equals `bootstrap_model()` (the arrays and their descriptive tables bit for bit, HTMT within four units in the last place), and the leave-one-out estimates behind BCa intervals equal `estimate_pls()` on the data less one case, under seminr 2.6.0 and 2.5.0 ([ADR-0006](../../docs/adr/0006-pls-sem-engine.md), amendment "two-stage interaction terms"). Product-indicator and orthogonal terms, and interaction terms in models with `reflective()` constructs, are handed to seminr, and a test checks that they are.
- PLSpredict (since 2 November 2026, version 0.1.0.9006; [`test-predict.R`](../../r/tests/testthat/test-predict.R)): `aw_predict_pls()` equals `seminr::predict_pls()` on the 79 models of composites among the 125 above (those without reflective constructs), with earliest and direct antecedents in turn and 5, 7 or 10 folds: the whole result object is identical (`identical(num.eq = FALSE)`), and so is the random-number state after the call. Further tests cover 1, 2 and 3 repetitions, leave-one-out, data with row names of their own, a single predicted indicator with and without repetitions, a model in which an exogenous construct does not reach every endogenous one, the average of the repetitions against `mean()` element by element, four cores against one, the printed `summary()`, and the hand-over of consistent-PLS and interaction models to seminr. They pass in continuous integration on Linux, where R uses OpenBLAS, whose rounding depends on the shape of each matrix product, and on macOS (arm64) and Windows, which use R's reference BLAS. The tests need seminr 2.6.0 and skip under 2.5.0, whose `predict_pls()` can loop forever with earliest antecedents ([ADR-0008](../../docs/adr/0008-pls-predict.md)).
- CVPAT (since 13 November 2026, version 0.1.0.9007; [`test-cvpat.R`](../../r/tests/testthat/test-cvpat.R)): `aw_assess_cvpat()` equals `seminrExtras::assess_cvpat()` on the 79 models of composites, with earliest and direct antecedents in turn, 5, 7 or 10 folds, and two-sided and one-sided tests: both tables, t-values and p-values included, are identical, and so are the warnings and the random-number state after the call. Further tests cover 2 and 3 repetitions, two cores, leave-one-out, a single-indicator construct, `seed = NULL`, `testtype = "less"` (on which `seminrExtras` 1.0.4 fails), the hand-over of consistent-PLS and interaction models to `seminrExtras`, and `aw_assess_cvpat_compare()` against `seminrExtras::assess_cvpat_compare()` on pairs of competing models. Since version 0.1.0.9008 the training sets skip HTMT and total effects; a test in [`test-predict.R`](../../r/tests/testthat/test-predict.R) compares that mode with the full one, bit for bit, on all 79 models.
- DEA (since 23 December 2026, version 0.2.0.9000; [`test-dea.R`](../../r/tests/testthat/test-dea.R)): `aw_dea()` agrees with `Benchmarking::dea()` within 1e-9 on 60 data sets in all eight settings and `aw_boot_dea()` with `dea.boot()`'s replicates from the same seed; more than 15,000 scores on ordinary and hard data are proved optimal by their weights and multipliers. [`research/dea/`](../../research/dea/README.md) adds 24,608 scores, 342 bootstraps and about 52,000 programs in exact fractions ([ADR-0016](../../docs/adr/0016-dea.md)).
- Panel models (since 23 December 2026, version 0.2.0.9000; [`test-panel.R`](../../r/tests/testthat/test-panel.R)): `aw_panel()` agrees with `plm()` within 1e-9 on 60 simulated panels, 30 of them unbalanced, in seven combinations of model and effects: coefficients, covariances, degrees of freedom, test statistics, variance components and fixed effects. So do the clustered, two-way clustered and Driscoll-Kraay covariances, the F, Breusch-Pagan and Hausman tests, and the bootstrap's estimates on every resample of 24 fits. Where `plm` is not the reference, `lm()` with dummy variables and a QR of every resample's rows are, on nine kinds of difficult data ([ADR-0017](../../docs/adr/0017-panel-models.md)). The Hausman tests leave out regressors that are the same for all units in a period, which `plm` counts; there the reference is computed from `plm`'s coefficients and covariances. [`research/panel/`](../../research/panel/README.md) shows where `plm`'s results depend on the mean of the response and what counting year dummies does to its Hausman tests.

## 5. Interpretation

1. **Against the code researchers actually write, the gain is large.** Most of the time of the `lm()` and `glm()` loops is spent building model frames and formula machinery for every replicate; the engines do only the arithmetic.
2. **Against the best hand-tuned R, the gain is modest but real:** 1.9 times for OLS and 3.25 times for GLM. Those loops already spend much of their time in the same Fortran QR; the engines save R's per-iteration allocation and copying.
3. **Same answers, by construction.** The engines call R's own random-number stream and R's own QR, and the GLM algorithm was matched to `glm.fit()` by black-box tests, so there is no "Arwad answer" to explain to a reviewer: it is R's answer, sooner.
4. **The PLS-SEM engine wins twice:** on arithmetic (one core of compiled code against seminr's R) and on overhead (seminr runs the whole estimation function for every resample and starts a cluster of R processes for every bootstrap). It does so on one core; with `cores = 4` it halves the time again for 10,000 resamples on this two-core laptop (less with consistent PLS, §3c). Where the engine's arithmetic doubles, as with the two estimations per resample of an interaction term, the gain shrinks (§3d: 6.8 times on four cores, against 14.4 times for the same data without the term in §3b).
5. **The GLM engine has room to grow.** About 0.38 ms per logistic fit is well above what the arithmetic needs; profiling the kernel (allocation per iteration, repeated `exp()` calls) is the next optimisation.
6. **A random stream that must be reproduced draw by draw bounds the gain.** CVPAT's bootstrap (§3f) takes 13.8 million draws that Arwad must take from R's stream, in R's order, to return the same p-values; they take two-thirds of its time, so CVPAT gains 8.5 times against 12.2 times for PLSpredict of the same design (§3e).

## 6. Found on the way

Matching `glm.fit()` bit for bit exposed two rounding differences in the compiler, fixed for every compiled function: `x ^ 2` is now computed as `x * x`, as R's arithmetic computes it (R's C function `R_pow()` can round squares differently on 64-bit Windows), and `sqrt()` is always the processor's correctly rounded square root (units are built with `-fno-math-errno`; otherwise GCC may call the C library's `sqrt()`, which on Windows rounds some results to the neighbouring double).

Matching seminr bit for bit required numerical details that no paper specifies, all established from seminr's outputs (clean room; [ADR-0006](../../docs/adr/0006-pls-sem-engine.md)): weights are normalised by the uncentred root mean square of their scores, not by the standard deviation; scores and inner proxies are re-standardised at every iteration; resample `b` uses `set.seed(seed + b)`, which is why seminr's results do not depend on the number of cores; HTMT uses absolute correlations and treats a single indicator's within-construct correlation as 1; cross-loadings are covariances multiplied by zero, so a negative covariance leaves a negative zero; and seminr's list of indicators becomes a matrix when every construct has the same number of indicators. Three statistics had to be compiled to R's exact rounding: `colMeans()`, `cov()` and `cor()` (of two vectors and of two matrices; `cor()` of a single matrix rounds differently). Mode B added two more details: of ten numerical forms of the same regression, only the explicit inverse of the block's indicator correlations times their correlations with the inner proxy, `solve(cor(Zj)) %*% cor(Zj, proxy)`, reproduces seminr's weights (the other nine differ by 2e-16 to 3e-15); and that needs `cor()` of a single matrix, which R computes as the covariance matrix divided by the double-precision square roots of its diagonal (diagonal exactly 1, the rest clamped to [−1, 1]), now compiled to that rule.

Consistent PLS added three findings ([ADR-0006](../../docs/adr/0006-pls-sem-engine.md), amendment of session 6). First, in a model with a reflective construct, seminr 2.5.0 corrects the correlations of every Mode A construct with two or more indicators by its rho_A, `composite()` constructs included, whereas the published method corrects only constructs modelled as common factors; the engine keeps seminr's rule, so that the bootstrap belongs to the estimate seminr produced. Second, seminr leaves out the resamples for which consistent PLS is undefined (a negative rho_A) and counts only the others in `boots`; the engine does the same and says so in a message. Third, and not limited to consistent PLS: `bootstrap_model()` estimates every resample with its default `maxIt` (300) and stop criterion (1e-7), whatever the model was estimated with. Until 0.1.0 the engine used the model's own settings, which gives different numbers for a model estimated with another stop criterion, or for a resample that needs more than 300 iterations under `maxIt` = 3,000. None of the published comparisons met either case (their arrays were identical to seminr's), but the engine now follows seminr.

seminr 2.6.0 (CRAN, 13 October 2026) changed consistent PLS, and the CI found it: the CI installs the current release while this laptop still had 2.5.0, so the consistent-PLS commit passed here and failed on every CI system. Version 2.6.0 treats composites as fully reliable, the published rule (the first finding above now describes 2.5.0 only), and leaves out of a bootstrap every resample whose solution is inadmissible. The thresholds of its five admissibility checks had to be measured by bisection: a reflective loading counts as above one only beyond 1 + 5e-9, and the construct correlation matrix implied by the structural model fails when its smallest eigenvalue is below 1e-8 ([ADR-0006](../../docs/adr/0006-pls-sem-engine.md), amendment "seminr 2.6.0"). The engine now follows the installed version, and the CI tests both.

A mistake caught by the benchmark: the first version of the PLS-SEM kernel assigned whole matrix columns, which the compiler does not support yet, and `aw_compile()` then runs a function in GNU R without an error. Its first benchmark therefore timed interpreted R (36.8 s for 1,000 resamples, slower than seminr on four cores) and its first validation run compared interpreted R with seminr. The kernel now assigns element by element, every result above comes from native code, and the tests now fail if the engine's code is not compiled or any call falls back to GNU R.

## 7. Environment and next steps

Intel Core i7-7600U (2 cores, 4 logical, 16 GB of memory; 2.8 GHz base clock, turbo up to 3.9 GHz), Windows 11, R 4.6.0 with its reference BLAS, seminr 2.5.0 (§1 to §3b) and 2.6.0 (§3c to §3f), seminrExtras 1.0.4 (§3f), Benchmarking 0.33 (§3g), plm 2.6-7 (§3h), Goose v2026.3, Rtools45 GCC 14.3. For the runs of 24 November 2026 (§3e, §3f), the power plan's maximum processor state, which is 99% on this laptop and so keeps the processor at its base clock, was set to 100% while plugged in, and a counter logged every 5 seconds showed the processor at 105 to 134% of its base clock (median 122%) throughout; §3g and §3h ran at the plan's own 99%, and the earlier sections did not record the processor's state. Mode B joined the native path on 28 October 2026, bias-corrected percentile intervals followed the same day (`aw_pls_ci()`, [ADR-0007](../../docs/adr/0007-pls-sem-confidence-intervals.md)), and consistent PLS in the evening (version 0.1.0.9000, matched to seminr 2.6.0 on 29 October, version 0.1.0.9001); BCa intervals and two-stage interaction terms followed on 29 October (versions 0.1.0.9002 and 0.1.0.9003), and a first stage that computes only the weights on 2 November (version 0.1.0.9004), PLSpredict on 2 and 3 November (version 0.1.0.9006), CVPAT and Q²predict on 13 November (version 0.1.0.9007), and training sets that skip HTMT and total effects on 23 November (version 0.1.0.9008). Next (ROADMAP Phase 2): the other PLS-SEM analyses that re-estimate the model many times (MICOM and multigroup analysis, FIMIX-PLS), higher-order constructs, and product-indicator and orthogonal interaction terms; then the remaining engines (panel models, ARIMA/GARCH, meta-analysis). For the run of 23 December 2026 (§3g) the maximum processor state stayed at 99%, so both programs ran at the processor's base clock, and the editor was open (0.8 of one of the four logical cores busy before the start).

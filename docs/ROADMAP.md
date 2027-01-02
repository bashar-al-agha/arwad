# Roadmap

Durations are estimates for a solo project lead working with AI agent teams ([AGENT_TEAM.md](AGENT_TEAM.md)). They will be re-estimated once Phase 0 produces real measurements.

## Phase 0: Foundations (2–4 weeks)

| # | Task | Output | Status (24 Oct 2026) |
|---|---|---|---|
| 0.1 | Install Goose v2026.3 (Windows x64 locally, Linux x64 in CI); compile and run the bundled samples; record versions | `bench/phase0/REPORT.md` §2 | ✅ Windows, TinyCC back end |
| 0.2 | Hand-write a Goose OLS kernel: Householder QR without pivoting for full-rank designs | `bench/phase0/ols_bootstrap.goose` | ✅ spike |
| 0.3 | Hand-write a nonparametric case bootstrap: B = 10,000, n = 1,000, k = 10, with resampling indices identical to R's | `bench/phase0/ols_bootstrap.goose` | ✅ spike (shared LCG; R's own RNG in Phase 1) |
| 0.4 | Bind both to R through a minimal C shim and `.Call`; confirm inputs are read without copying | [`poc/`](../poc/) | ✅ 1.59× faster than R's best loop; 46× less R memory |
| 0.5 | Equivalence harness; report maximum absolute and relative error | `bench/phase0/compare.R`, `poc/run_poc.R` | ✅ max relative error 8.5e-15 |
| 0.6 | Benchmark harness ([BENCHMARK_METHOD.md](BENCHMARK_METHOD.md)): wall time and peak memory, including an optimising back end | `bench/phase0/` | ◐ TinyCC and GCC -O2 timed; R-side memory measured; parallel and whole-process memory pending |
| 0.7 | Report with raw data, whatever the result | [`bench/phase0/REPORT.md`](../bench/phase0/REPORT.md) | ✅ preliminary |

**Exit:** the report exists; equivalence is within 1e-9 relative error; a decision memo says *proceed*, *adjust* or *change back end*. **Met (24 Oct 2026):** the report's verdict is *proceed*, with the strategy adjustment in its §5 (call BLAS/LAPACK for dense work; target R's per-iteration overheads). Still open from 0.6: parallel workers and whole-process memory, now tracked under Phase 3 and Phase 1 respectively.

## Phase 1: Compiler vertical slice (2–4 months)

| # | Task | Status (26 Oct 2026) |
|---|---|---|
| 1.1 | `arwad` R package skeleton ([`r/`](../r/)) that passes `R CMD check` on Windows, Linux and macOS | ✅ Status OK on Linux, macOS (arm64) and Windows in CI, with Goose installed and the corpus compiled ([`.github/workflows/r-check.yml`](../.github/workflows/r-check.yml)) |
| 1.2 | Front end, type inference and Goose emitter; content-hash cache | ◐ slice 1: scalars and vectors, one type per variable, guarded native execution ([ADR-0005](adr/0005-guarded-native-execution.md)); typed IR and memory planner pending |
| 1.3 | `aw_compile(f)` for [spec/subset-v0.md](../spec/subset-v0.md), with fallback and a recorded reason | ◐ slice 1 of the subset (see the status column in the spec) |
| 1.4 | Build paths: an optimising C compiler through `R CMD SHLIB` (fallback); a direct-compiler path with the Goose runtime compiled once; dispatch checked in C; TinyCC for interactive use | ◐ direct path and C-side dispatch done: first call about 1 s per signature (was 3.8–5.3 s), 4.5 µs per call (was 33 µs); loops 11–33× faster than R's byte code ([bench/phase1/REPORT.md](../bench/phase1/REPORT.md)); TinyCC pending |
| 1.5 | Bit-exact R random-number generation in the static tier (Mersenne-Twister, inversion normals, rejection `sample()`) | ✅ `runif`, `rnorm`, `sample` and `sample.int` from R's own generators, bit-identical streams, seed restored on bailout (26 Oct 2026) |
| 1.6 | Test corpus of 200 functions (hand-written, agent-generated, and mined from CRAN where licences allow), each with an equivalence test | ✅ 201 functions ([`r/inst/corpus/`](../r/inst/corpus/)), all native and bit-identical to GNU R on Linux, macOS and Windows |
| 1.7 | Slice 2: vectorised arithmetic with recycling, `mean`/`min`/`max`, `c()`, masks and index vectors (2a); matrices and `m[i, j]`, `%*%`, `t`, `crossprod`, `solve` through LAPACK (2b) | ✅ 2a and 2b done (26 Oct 2026): vectors; matrices; `%*%`, `crossprod`, `solve` through R's BLAS and LAPACK |

**Exit:** every corpus function either compiles or falls back correctly; all compiled functions match GNU R within 1e-9; no memory errors under AddressSanitizer.

**Exit met (verified 27 Oct 2026).** All 201 corpus functions compile and run natively, and their results are bit-identical to GNU R (stricter than 1e-9) on Linux, macOS (arm64) and Windows in CI; the fallback and bailout tests show that unsupported constructs and R's error cases go to GNU R with a recorded reason; the `asan` CI job built every unit with `-fsanitize=address` and ran the whole suite, 1,554 corpus checks included, with no sanitizer error; `R CMD check` is OK on all three systems. Carried into Phase 2: the typed IR and memory planner of 1.2 (code generation is direct from R's language objects today) and the optional TinyCC path of 1.4.

## Phase 2: Statistical engines (4–8 months)

Each engine is validated against its reference package on 50 datasets.

| Engine | Reference | Status (28 Oct 2026) |
|---|---|---|
| OLS, WLS, GLM (IRLS) | `stats::lm`, `stats::glm` | ✅ Done (23 Dec 2026). OLS: `.lm.fit()` compiled through R's own LINPACK, bit-identical on 55 designs; engine `aw_boot_ols()` (bootstrap) 43.7× faster than an `lm()` loop. GLM (27 Oct 2026): `aw_glm_fit()` and `aw_boot_glm()` for binomial, Poisson and Gaussian models, bit-identical to `glm.fit()` on 55 designs per family, warnings included ([bench/phase2/REPORT.md](../bench/phase2/REPORT.md)). WLS (23 Dec 2026): `aw_boot_ols(weights = )` gives the coefficients of `lm(weights = )` on every resample of 50 designs, bit for bit; `aw_glm_fit()` takes weights as `glm.fit()` does |
| PLS-SEM path algorithm with 10,000-replicate bootstrap and bias-corrected percentile intervals | `seminr` | ✅ Done (28 Oct 2026): path algorithm and bootstrap (27 Oct 2026): `aw_boot_pls()`, a drop-in for `seminr::bootstrap_model()` (Mode A and, since 28 Oct 2026, Mode B composites; path weighting), bit-identical to `seminr` on every native model in the test set (HTMT within four units in the last place); 10,000 resamples of the ECSI model in 12.5 s on four cores instead of 241 s for seminr on the same cores (27 s on one core; 28 Oct 2026, after the compiler learnt to keep column statistics); `cores =` runs resamples in parallel with identical results ([bench/phase2/REPORT.md](../bench/phase2/REPORT.md), [ADR-0006](adr/0006-pls-sem-engine.md)). Bias-corrected percentile intervals for every coefficient and for specific indirect effects: `aw_pls_ci()`, percentile limits bit-identical to `seminr`'s `summary()` on all 80 test models, bias correction as `boot::boot.ci()` ([ADR-0007](adr/0007-pls-sem-confidence-intervals.md)). Consistent PLS for `reflective()` constructs native since 28 Oct 2026 (session 6), bit-identical to `seminr` on 46 test models, including the resamples it leaves out; the same change made the resamples use `seminr`'s default `maxIt` and stop criterion, as `bootstrap_model()` does ([ADR-0006](adr/0006-pls-sem-engine.md), amendment). Since 29 Oct 2026 the engine follows the installed `seminr`: 2.6.0 treats composites as fully reliable and leaves out inadmissible resamples, 2.5.0 corrects Mode A composites in mixed models; the CI tests both. 10,000 resamples of the ECSI model with every construct reflective: 20.0 s on four cores against 169.8 s for `seminr` 2.6.0 (8.5×; [REPORT §3c](../bench/phase2/REPORT.md)). BCa intervals since 29 Oct 2026: `aw_pls_ci(type = "bca")`, the jackknife in the compiled kernel ([ADR-0007](adr/0007-pls-sem-confidence-intervals.md), amendment). Two-stage interaction terms (moderation, `seminr`'s default, and quadratic terms) native since 29 Oct 2026, bit-identical to `seminr` on 34 test models ([ADR-0006](adr/0006-pls-sem-engine.md), amendment); 10,000 resamples of the Primer's moderation model: 57.6 s on four cores against 390.1 s for `seminr` 2.6.0 (6.8×, three rounds; [REPORT §3d](../bench/phase2/REPORT.md)); the first stage computes only the weights since version 0.1.0.9004. Next, beyond this row: the re-estimation analyses of the next row; higher-order constructs; product-indicator and orthogonal terms |
| PLS-SEM analyses that re-estimate the model hundreds or thousands of times, as the project lead's PLS-SEM protocol requires: PLSpredict and CVPAT (k-fold cross-validated prediction, 10 folds × 10 repetitions), MICOM and the permutation test of multigroup analysis, bootstrap multigroup analysis, FIMIX-PLS segmentation (many EM starts), PLS-POS segmentation (two estimations for every case the search tries to move), CTA-PLS (bootstrapped tetrads), the Gaussian copula's bootstrap | `seminr` (`predict_pls()`, `estimate_pls_mga()`); `seminrExtras` 1.0.4 (`assess_cvpat()`, `assess_fimix()`, `assess_pos()`, `assess_cta()`); `cSEM` (`testCVPAT()`, `testMGD()`, `testMICOM()`); SmartPLS for FIMIX-PLS on the Primer's example | ◐ PLSpredict done (2 Nov 2026): `aw_predict_pls()`, a drop-in for `seminr::predict_pls()` that draws the same folds from the same random-number stream, estimates every training set with the compiled kernel and returns `predict_pls()`'s object bit for bit, on all 79 models of composites in the test set (earliest and direct antecedents, 5 to 10 folds, repetitions, leave-one-out; [ADR-0008](adr/0008-pls-predict.md)). CVPAT and Q²predict done (13 Nov 2026): `aw_assess_cvpat()`, `aw_assess_cvpat_compare()` and `aw_q2_predict()` (plus `out$q2_predict` on `aw_predict_pls()`), matching `seminrExtras` 1.0.4 bit for bit across all 79 composite models with a compiled paired-bootstrap kernel, plus a working `testtype = "less"` ([ADR-0008](adr/0008-pls-predict.md), amendment). Benchmarked 24 Nov 2026 ([REPORT §3e, §3f](../bench/phase2/REPORT.md)): PLSpredict 12.2 times faster than `seminr::predict_pls()`, CVPAT 8.5 times faster than `seminrExtras::assess_cvpat()`. Bootstrap PLS-MGA done (24 Nov 2026): `aw_estimate_pls_mga()`, bit for bit `seminr::estimate_pls_mga()` ([ADR-0009](adr/0009-micom-and-mga.md)). MICOM done (21 Dec 2026): `aw_test_micom()`, Henseler, Ringle and Sarstedt's (2016) three steps for two groups with 5,000 permutations by default, the permutations estimated by the compiled kernel and identical to a `seminr`-estimated version on 125 test models, the statistics within 1e-10 of `cSEM::testMICOM()` on standardized data sorted by group; where `cSEM` 0.6.1 differs, ADR-0009 says why (decision 4a). Permutation MGA done (21 Dec 2026): `aw_test_mga_perm()`, Chin and Dibbern's (2010) test with cSEM 0.7.1's within-group standardization and Phipson and Smyth's p-value, identical to a `seminr`-estimated version on 157 test models (34 with interaction terms) and reproducing cSEM's permutation values when given cSEM's own permutations ([ADR-0009](adr/0009-micom-and-mga.md), decision 5). FIMIX-PLS done (21 Dec 2026): `aw_assess_fimix()` and `aw_assess_fimix_compare()`, drop-ins for `seminrExtras::assess_fimix()` and `assess_fimix_compare()` 1.0.4 that return their objects bit for bit except the MDL5 criterion, with the same warnings and random-number state, on the 159 PLS-SEM test models; each EM iteration's regressions and normal densities are compiled (the compiler now handles `dnorm()` through R's own C function), and the exponentials stay R's vector code, because on Windows R's vector `exp()` rounds some arguments near 0 differently from the C library's ([ADR-0010](adr/0010-fimix-pls.md)). MDL5 follows the literature's factor 5, where `seminrExtras` uses log(N) / 2 per parameter (ADR-0010, decision 6). Open: compiled `exp()` of vectors on Windows. CTA-PLS done (21 Dec 2026): `aw_assess_cta()`, a drop-in for `seminrExtras::assess_cta()` 1.0.4 that returns its object bit for bit with the bootstrap compiled, except that common factors count as reflective and Mode A higher-order constructs are labelled so ([ADR-0011](adr/0011-cta-pls.md), decision 6; reported upstream). Gaussian copula done (21 Dec 2026): `aw_assess_copula()`, the adjusted estimator and general framework of Liengaard et al. (2025) with a compiled bootstrap; no R reference exists, so it follows the paper, and a comparison with SmartPLS output is open ([ADR-0012](adr/0012-gaussian-copula.md)). IPMA done (21 Dec 2026): `aw_assess_ipma()`, a drop-in for `seminrExtras::assess_ipma()` 1.0.4 ([ADR-0013](adr/0013-ipma.md)). NCA done (21 Dec 2026): `aw_assess_nca()`, a drop-in for `seminrExtras::assess_nca()` 1.0.4 except the CR-FDH area's last bits ([ADR-0014](adr/0014-nca.md)). cIPMA done (21 Dec 2026): `aw_assess_cipma()`. PLS-POS done (22 Dec 2026): `aw_assess_pos()`, `aw_assess_pos_compare()` and `aw_pos_segments()`, drop-ins for `seminrExtras::assess_pos()`, `assess_pos_compare()` and `pos_segments()` 1.0.4 with the re-estimations of the hill climbing in the compiled kernel, bit for bit on all 153 of the 159 test models for which `seminrExtras` returns a solution ([ADR-0015](adr/0015-pls-pos.md)) |
| DEA (CCR and BCC; input and output orientation) | `Benchmarking` | ✅ Done (23 Dec 2026): `aw_dea()`, crs, vrs, drs and irs in both orientations with slacks, weights and multipliers, and `aw_boot_dea()`, the smoothed bootstrap of Simar and Wilson (1998) with `dea.boot()`'s random numbers, solved by a compiled dual simplex method. Within 1e-9 of `Benchmarking` 0.33 on 60 test data sets; every score is also proved optimal by its weights and multipliers, and where the packages differ by more, exact fractions confirm Arwad's score ([ADR-0016](adr/0016-dea.md), [research/dea/](../research/dea/README.md)). 2,000 replicates for 100 units take 4.3 s on one core against 34.9 s for `dea.boot()`, 8.1 times faster ([REPORT §3g](../bench/phase2/REPORT.md)) |
| Panel fixed and random effects; Hausman test | `plm` | ✅ Done (23 Dec 2026): `aw_panel()` (fixed effects of units, periods or both, random effects of Swamy and Arora, between, pooled; balanced and unbalanced), `aw_panel_vcov()` (clustered, two-way clustered, Driscoll-Kraay), `aw_panel_tests()` and `aw_hausman()` (F, Breusch-Pagan, Hausman in the classical, the clustered and the bootstrap form), and `aw_boot_panel()`, a compiled bootstrap over units that works on each unit's sums instead of its rows. Within 1e-9 of `plm` 2.6-7 on 60 simulated panels, and `plm()`'s estimates on every resample ([ADR-0017](adr/0017-panel-models.md)). 1,000 resamples of a random-effects model with 100 units take 0.04 s against 40.0 s for a loop over `plm()`; most of the gain is the method ([REPORT §3h](../bench/phase2/REPORT.md)). In unbalanced panels two of `plm`'s results depend on the mean of the response, and its Hausman tests count year dummies, which makes them unreliable; Arwad's do neither ([research/panel/](../research/panel/README.md)). Beyond the reference package: `aw_panel_wild()`, inference with few units ([ADR-0018](adr/0018-few-units.md)), and `aw_panel_robustness()`, the check of a conclusion over all defensible models ([ADR-0019](adr/0019-panel-robustness.md)) |
| ARIMA likelihood | `stats::arima` | ✅ Done (23 Dec 2026): `aw_arima()`, the exact likelihood with seasons, regressors and missing values, maximised from many starting points; `aw_arima_select()`, all models up to a size compared, the number of differences included; `predict()` and `aw_forecast_check()`. The likelihood equals the multivariate normal distribution's within 1e-9 per value, and `arima()`'s where that is right; in 245 models of 27 series that ship with R, `arima()` reported a wrong likelihood for 16, stopped with an error for 8 and below the maximum for 47 ([ADR-0020](adr/0020-arima.md), [research/arima/](../research/arima/README.md)). Beyond the reference: `aw_its()`, interrupted time series with tests that hold in short series ([ADR-0021](adr/0021-interrupted-time-series.md)) |
| GARCH(1,1) family | `rugarch`, `tsgarch` | ✅ Done (24 Dec 2026): `aw_garch()`, GARCH, GJR and EGARCH up to five lags, with ARMA terms, regressors in the mean and in the variance, the volatility in the mean, and normal or Student's t shocks; `predict()` and `aw_garch_check()`. All digits of the published benchmark for GARCH software, and the maxima of `tsgarch` and `rugarch` in 24 models of 4 stock indices within 1e-6. Beyond the reference packages: tests by simulated series, wrong in 1% to 7% of the series without an effect, where the usual tests with robust standard errors are wrong in 3% to 21%; no false peaks of EGARCH; and checks of the conclusion ([ADR-0022](adr/0022-garch.md), [research/garch/](../research/garch/README.md)) |
| Meta-analysis: fixed effect and random effects (REML) | `metafor` | ✅ Done (24 Dec 2026): `aw_effect()`, ten effect measures, and `aw_meta()`, random effects with one or several effects per study, moderators, limits for a new study, heterogeneity with limits, forest and funnel plots. The same as `metafor` within 1e-9 on 400 random meta-analyses with one effect per study and, at the same variances, on 100 with several, and as `clubSandwich` for the robust tests. Beyond the reference package: tests that hold with few studies, wrong in at most 6% of the simulated cases, where the usual ones are wrong in up to 34%, and checks of the conclusion ([ADR-0023](adr/0023-meta-analysis.md), [research/meta/](../research/meta/README.md)) |

Data frames enter the static tier as column sets of known types.

**Exit:** every engine passes equivalence; benchmark report published internally; preprint drafted.

## Measurement robustness research

The experimental R function `aw_measurement_robustness()` evaluates one
prespecified claim across item omissions and correlated errors. The
[statistical design](../research/measurement/design.md) defines the
estimand, assumptions and joint error control. See the
[validation record](../research/measurement/README.md) for reproducible
examples, calibration and limitations. Independent methods review and
broader comparisons with fitted measurement models remain open.

The companion `aw_latent_robustness()` replaces the external reliability
assumption with a two-factor congeneric model for the valid indicators.
Its [derivation](../research/measurement/latent-design.md) shows how
item pairs constrain the factor correlation when the identities of
invalid items are unknown. [Numerical checks and limitations](../research/measurement/latent-results.md)
include an independent linear program, simulations and a questionnaire
example. No priority or superiority claim is attached to these prototypes.

`aw_path_robustness()` now extends the analysis to three factors.
The [path derivation](../research/measurement/path-design.md) describes
the signed bounds, correlation geometry and joint treatment of invalid
items. The [validation record](../research/measurement/path-results.md)
includes analytic checks and simulated path recovery. Independent methods
review and calibration under other data designs remain open.

The experimental ordinal audit (`aw_ordinal_bounds()`, `aw_ordinal_audit()`,
`aw_ordinal_items()`) asks the same question of one prespecified pair of
ordered survey items: does a conclusion about latent Kendall tau survive a
known number of missing records and a stated allowance for miscoded ones?
See the [derivation and assumptions](../research/ordinal/VALIDITY.md); the
tests include 554 cases against an independent implementation. Independent
methods review and the [prospective validation study](../research/ordinal/NEXT-STUDY.md)
remain open.

## The specification and its checks (since 29 December 2026)

Arwad owns the statistical specification; R, Goose and Blood are implementation technologies underneath it ([ADR-0025](adr/0025-specification.md)). Each method gets a specification in [`spec/methods/`](../spec/methods/) with numbered laws, and each law a test. Blood, a young language with property tests, comes in step by step.

| Step | State on 2 January 2027 |
|---|---|
| Specifications with laws | ✅ Three: generalised linear models (GLM-1 to GLM-10), the count behind PLS-MGA (MGA-1 and MGA-2), and the pairing of the cases in a CVPAT comparison (PAIR-1 to PAIR-5, [ADR-0026](adr/0026-checked-cvpat.md) and [ADR-0027](adr/0027-same-folds.md)) |
| Blood, step 1: the laws are checked on random data, with the engines that users get | ✅ 13 of the 17 laws, after every change; the other four in R |
| The first mistake that Arwad detects because of a specification | ✅ `aw_glm_check()`: a coefficient without a finite estimate |
| Specifications of meta-analysis, DEA, ARIMA, GARCH, panel models and the PLS-SEM analyses | Next, one by one |
| Blood, step 2: a checker as a program of its own, on the desktop and in the browser | When three methods that estimate something have their laws |
| Blood, step 3: a second, independent implementation of chosen methods | When Blood is no longer called pre-alpha |
| Blood, step 4: a back end beside Goose | By an ADR of its own |
| Numbers that carry their dependence, so that a difference or a product of two estimates gets its right limits by itself | Needs a design first |
| A record of an analysis that another program can check without Arwad | Needs a design first |

## Phase 3: Parallel and WebAssembly (2–4 months)

- ✅ Engines that come ready-made with the package (24 Dec 2026): the native code of all engines (14 then, 16 on 2 January 2027), written by [`scripts/engines.R`](../scripts/engines.R), so that users need neither Goose nor, for binary packages, a C compiler. Built and tested on GitHub after every change, without Goose, on Linux, macOS and Windows ([ADR-0024](adr/0024-ready-made-engines.md)). Installed with `install.packages("arwad", repos = c("https://arwad.dev", getOption("repos")))`. This C code is also the basis of the WebAssembly build.
- Share-nothing parallel resampling through Goose worker programs.
- WebAssembly build of the static tier (Goose → C → wasm) and a browser demo: load a CSV and run a 5,000-replicate bootstrap locally.
- Methods paper submitted (*Journal of Statistical Software* or *The R Journal*).
- First public release, subject to the project lead's decision in [ADR-0003](adr/0003-mit-licence-dco-clean-room.md).

**Exit:** demo live; paper submitted; v0.1.0 tagged with a Zenodo DOI.

## Phase 4: Standalone runtime (12–24 months)

- ADR choosing the implementation language of the dynamic tier. Candidates: Rust, C++, Zig and, after steps 1 to 3 of [ADR-0025](adr/0025-specification.md), Blood.
- Evaluator for full R semantics; base and recommended packages; package loader; R C-API layer prioritised by the symbol census ([COMPATIBILITY.md](COMPATIBILITY.md)).
- Nightly CRAN dashboard.

**Exit:** at least 50% of CRAN packages pass natively (L1 + L2).

## Phase 5: Full ecosystem (24 months and beyond)

- S4 and `methods` completeness, Rcpp coverage, graphics devices, Fortran toolchain integration, tcltk, and the long tail.

**Exit:** at least 95%, then 99%, of CRAN passes natively, and Arwad runs without GNU R installed.

## Decided now, decided later

| Decided now | Decided later (by ADR) |
|---|---|
| Two-tier architecture ([ADR-0001](adr/0001-two-tier-runtime.md)) | Implementation language of the dynamic tier (start of Phase 4) |
| Goose as the first native back end ([ADR-0002](adr/0002-goose-native-backend.md)) | |
| MIT (the Apache License 2.0 since 2 November 2026), DCO, clean room, no patent, the name Arwad ([ADR-0003](adr/0003-mit-licence-dco-clean-room.md)) | |
| Numerical-equivalence gate ([ADR-0004](adr/0004-numerical-equivalence-gate.md)) | |
| Guarded native execution with GNU R as the fallback ([ADR-0005](adr/0005-guarded-native-execution.md)) | |
| Arwad owns the statistical specification; R, Goose and Blood are implementation technologies underneath it ([ADR-0025](adr/0025-specification.md)) | Blood as a second implementation and as a back end (steps 3 and 4 of ADR-0025) |

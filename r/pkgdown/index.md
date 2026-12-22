<img class="arwad-banner arwad-banner-light" src="arwad-banner-light.png" alt="Arwad: R, compiled. A statistical programming language.">
<img class="arwad-banner arwad-banner-dark" src="arwad-banner-dark.png" alt="Arwad: R, compiled. A statistical programming language.">

<p class="arwad-lead"><strong>Keep writing R and keep all of CRAN.</strong> Arwad compiles the numerical work to native code and returns exactly the answers R gives, bit for bit.</p>

<p class="arwad-actions"><a class="arwad-primary" href="articles/get-started.html">Get started</a><a href="articles/pls-sem.html">PLS-SEM, step by step</a><a href="articles/conclusion-checks.html">Does the conclusion hold?</a><a href="articles/about.html#verified-results">Verified results</a></p>

- <span class="arwad-figure">19.3×</span> faster PLS-SEM bootstrap than `seminr` on the same four cores: 10,000 resamples of the ECSI model in 12.5 s instead of 241.4 s.
- <span class="arwad-figure">43.7×</span> faster regression bootstrap than the usual `lm()` loop.
- <span class="arwad-figure">Bit for bit</span> the estimates of GNU R and `seminr`, on Linux, macOS and Windows in every test run.
- <span class="arwad-figure">206</span> R functions in the equivalence corpus, every one compiled.

Preliminary figures from one laptop; the method and the raw data are in the [benchmark report](https://github.com/bashar-al-agha/arwad/blob/main/bench/phase2/REPORT.md).

## For PLS-SEM researchers

**The same object, the same numbers, sooner.** Estimate the model with `seminr` as usual. One line swaps its bootstrap for Arwad's compiled engine, which draws the same resamples and returns `seminr`'s own result object, so `summary()`, plots and confidence intervals work unchanged.

```r
library(seminr)
library(arwad)
model <- estimate_pls(mobi, measurement, structure)
# was: bootstrap_model(model, nboot = 10000, seed = 123)
boot <- aw_boot_pls(model, nboot = 10000, seed = 123, cores = 4)
summary(boot)$bootstrapped_paths
```

`measurement` and `structure` are the usual `constructs()` and `relationships()`. Path coefficients, loadings, weights and total effects are identical to `bootstrap_model()`'s; models the engine does not cover yet are passed to `seminr` itself. The [step-by-step guide](articles/pls-sem.html) goes from the model to BC and BCa intervals, indirect effects, moderation, CVPAT, PLSpredict and the report.

## Does the conclusion hold?

**Four checks for survey studies (experimental).** Would your conclusion still stand if some answers were wrong, the scales less reliable than they look, or one question measured something else? `aw_ordinal_items()`, `aw_measurement_robustness()`, `aw_latent_robustness()` and `aw_path_robustness()` answer from the data you already have. The [guide](articles/conclusion-checks.html) says which one fits your worry, how to run it and how to report it.

## Why Arwad

**R's answers, bit for bit.** Compiled code draws from R's own random-number streams and calls R's own BLAS, LAPACK and QR. Every engine is checked against its reference package on Linux, macOS and Windows in every test run.

**Native speed, no new language.** Loops run 11 to 33 times faster than R's byte code, and the bootstrap engines 7 to 15 times faster than the same algorithm in R. Nothing has to be rewritten in C or C++.

**All of CRAN, still there.** Arwad is an R package today: it compiles the functions you choose and leaves the rest to GNU R. Anything it cannot compile runs in R, with a message that says why.

## What Arwad covers

Each analysis is checked against its reference package; the design decision records (ADRs) state how.

| Analysis | Arwad | Checked against | Agreement |
|---|---|---|---|
| Compile your own functions | `aw_compile()` | GNU R | bit for bit on the 206-function corpus |
| Regression bootstrap (OLS) | `aw_boot_ols()` | `stats::lm` | bit for bit on 55 designs |
| Generalised linear models: logistic, Poisson, Gaussian | `aw_glm_fit()`, `aw_boot_glm()` | `stats::glm` | identical on 165 fits, warnings included |
| PLS-SEM bootstrap | `aw_boot_pls()` | `seminr` | bit for bit on 159 models (HTMT within four units in the last place) ([ADR-0006](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0006-pls-sem-engine.md)) |
| BC and BCa confidence intervals | `aw_pls_ci()` | `seminr`, `boot` | percentile limits bit for bit on 80 models ([ADR-0007](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0007-pls-sem-confidence-intervals.md)) |
| PLSpredict, Q²predict, CVPAT | `aw_predict_pls()`, `aw_q2_predict()`, `aw_assess_cvpat()` | `seminr`, `seminrExtras` | bit for bit ([ADR-0008](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0008-pls-predict.md)) |
| MICOM, permutation test, PLS-MGA * | `aw_test_micom()`, `aw_test_mga_perm()`, `aw_estimate_pls_mga()` | `cSEM`, `seminr` | PLS-MGA bit for bit; MICOM and the permutation test within 3.3e-15 of `cSEM` ([ADR-0009](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0009-micom-and-mga.md)) |
| FIMIX-PLS * | `aw_assess_fimix()`, `aw_assess_fimix_compare()` | `seminrExtras` | bit for bit on 159 models; MDL5 as in the literature ([ADR-0010](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0010-fimix-pls.md)) |
| PLS-POS * | `aw_assess_pos()`, `aw_assess_pos_compare()`, `aw_pos_segments()` | `seminrExtras` | bit for bit on 159 models; deliberate differences documented ([ADR-0015](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0015-pls-pos.md)) |
| CTA-PLS * | `aw_assess_cta()` | `seminrExtras` | bit for bit on 159 models ([ADR-0011](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0011-cta-pls.md)) |
| Gaussian copula (endogeneity) * | `aw_assess_copula()` | Liengaard et al. (2025); `nortest` | no R reference: follows the paper ([ADR-0012](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0012-gaussian-copula.md)) |
| IPMA, NCA, cIPMA * | `aw_assess_ipma()`, `aw_assess_nca()`, `aw_assess_cipma()` | `seminrExtras` | bit for bit, with two documented last-bit gaps ([ADR-0013](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0013-ipma.md), [ADR-0014](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0014-nca.md)) |
| Conclusion checks (experimental) * | `aw_ordinal_items()`, `aw_measurement_robustness()`, `aw_latent_robustness()`, `aw_path_robustness()` | simulations and a real questionnaire | new methods, no reference package ([results](https://github.com/bashar-al-agha/arwad/tree/main/research/measurement)) |
| Data envelopment analysis (CCR, BCC) | planned | `Benchmarking` | |
| Panel models: fixed and random effects, Hausman test | planned | `plm` | |
| ARIMA and GARCH likelihoods | planned | `stats::arima`, `rugarch` | |
| Meta-analysis: fixed and random effects (REML) | planned | `metafor` | |

\* In the development version on GitHub, not in release 0.2.0.

## Install

```r
# install.packages("remotes")
remotes::install_github("bashar-al-agha/arwad", subdir = "r")
```

Compiling needs Goose v2026.3 and the C compiler R uses for packages (Rtools on Windows); `aw_toolchain()` says whether both were found. Without them every function still runs, in GNU R. Step by step: [Get started](articles/get-started.html).

## Status

This site documents the development version on GitHub (0.2.0.9000); see [what changed](news/index.html). The latest archived release is **0.2.0** (24 November 2026). Phase 1, the compiler slice, is complete; Phase 2, the statistical engines, is under way ([roadmap](https://github.com/bashar-al-agha/arwad/blob/main/docs/ROADMAP.md)).

## Cite

> Al Agha, B. (2026). *Arwad: R, compiled* (Version 0.2.0) [Computer software]. Zenodo. <https://doi.org/10.5281/zenodo.24496190>

[10.5281/zenodo.23725077](https://doi.org/10.5281/zenodo.23725077) always points to the newest release. GitHub's *Cite this repository* button reads the same details from [`CITATION.cff`](https://github.com/bashar-al-agha/arwad/blob/main/CITATION.cff).

Arwad is developed by Dr. Bashar Al Agha ([ORCID 0009-0004-5178-2345](https://orcid.org/0009-0004-5178-2345)) under the [Apache License 2.0](https://github.com/bashar-al-agha/arwad/blob/main/LICENSE).

# ADR-0024: The engines come ready-made with the package

**Status:** Accepted, 24 December 2026 · **Code:** [`r/R/ready.R`](../../r/R/ready.R), [`scripts/engines.R`](../../scripts/engines.R), [`.github/workflows/r-check.yml`](../../.github/workflows/r-check.yml) · **Tests:** [`test-ready.R`](../../r/tests/testthat/test-ready.R), and the tests of every engine

## Context

The first call of an engine such as `aw_garch()` writes Goose code, compiles it to C with Goose, and compiles the C with the compiler that R uses for packages. That needs a download of Goose, a setting, on Windows also Rtools, and up to half a minute for the largest engine. Without them everything runs in GNU R with the same results, but a bootstrap that takes a second as native code then takes minutes or hours. Most researchers have neither tool, and their universities' computers often do not allow installing them.

None of this is necessary. Goose and a C compiler are needed to make native code, not to run it. A user's own function has to be compiled on the user's computer, because nobody has seen it before. But the 14 engines of the package are the same for everybody.

## Decision

1. **The package for users brings its engines.** [`scripts/engines.R`](../../scripts/engines.R) writes the C code of all engines into a copy of the package. Installed from source, this copy needs only the usual compiler; as a binary package it needs nothing. Goose is needed only for `aw_compile()` with functions of one's own.
2. **The repository keeps only the R functions.** The C code (4.3 MB) is written new for every package, from the same R functions by the same code generator, and never edited. So there is one source, the readable one, and the equivalence tests against GNU R test what the users get.
3. **The same dispatcher.** An engine is called as before: the types of the arguments are checked, and unusual cases go back to GNU R. Only the origin of the native code differs. [`aw_explain()`](../../r/R/compile.R) says "came with the package".
4. **An engine that does not belong to its R function is an error of the tests, not of the users.** For every engine, a test generates the code again and compares its hash with the one in the package. This test runs on Linux and Windows, not on Apple silicon: R has no long doubles there and reads very large and very small constants, such as `1e300`, with another last digit (see `?.Machine`). Generated on such a Mac, the code of the four engines with such constants differs from the code in the package; the code of the other ten is the same. The package contains the same files for all systems, so nothing stays unchecked.
5. **Everything is tested without Goose.** GitHub builds the package once, installs it on Linux, macOS and Windows without Goose, and runs all tests there. Only the tests of the compiler itself are left out. The finished packages, also for the previous version of R and for Intel Macs, are laid out as a package repository, as `install.packages()` expects it.
6. **Small jobs.** `aw_dea()` and `aw_boot_panel()` let GNU R do small jobs, to spare the user a build of half a minute. With a ready-made engine there is no build, and they always use it.
7. **arwad.dev is the package repository.** After every check that passes, the site is built again and takes the packages of that check: `install.packages("arwad", repos = c("https://arwad.dev", getOption("repos")))`. This needs no other service and no account. The packages are those of the development version; releases keep their own DOI. A listing at r-universe can be added later.

`options(arwad.ready = FALSE)` builds the engines on the user's computer as before.

## Results

The first call in a new R session, on the laptop of the [benchmarks](../BENCHMARK_METHOD.md) (Windows 11, R 4.6.0), in seconds:

| First call | with Goose, nothing built yet | with Goose, built before | ready-made |
|---|---|---|---|
| `aw_boot_ols()`, 200 rows, 999 samples | 5.9 | 0.09 | 0.03 |
| `aw_boot_glm()`, logit, 200 rows, 999 samples | 3.8 | 0.42 | 0.37 |
| `aw_arima()`, ARMA(1, 1), 120 values | 23.9 | 1.1 | 0.21 |
| `aw_garch()`, 500 values, 99 simulated series | 49.4 | 2.6 | 0.65 |
| `aw_meta()`, 12 studies with two effects each, 999 samples | 9.1 | 0.75 | 0.41 |

All results are the same to the last bit in the three columns. The whole test suite passes without Goose; only the tests of the compiler are left out, because they compile functions of their own.

The source package has 1.3 MB instead of 0.5 MB, the installed one 0.6 MB more. Writing the C code takes about one minute, compiling it a few minutes; both are done once, on GitHub. Only who installs from source, as on Linux, waits for the compiler, once.

## Consequences

- The runtime of Goose (Apache License 2.0) becomes part of the package that users install; its author is named in `DESCRIPTION` and in `NOTICE`.
- Each engine contains its own copy of this runtime, because two programs of Goose cannot share one. In the installed package this costs about 10 KB for each engine.
- CRAN does not accept compiled code that can end R or write to its output directly. The runtime contains such functions. An ordinary error in an engine goes back to GNU R before it reaches them, but this has to change before a submission to CRAN.
- GitHub keeps the packages of a check for 90 days. The site keeps its packages for as long as it is not built again; to build it after more than 90 days without a check, run the check first.

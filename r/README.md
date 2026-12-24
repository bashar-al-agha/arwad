# arwad (R package)

`aw_compile()` compiles an R function written in the statistical subset of R ([spec/subset-v0.md](../spec/subset-v0.md)) to native code through [Goose](https://github.com/aardappel/goose) and the C compiler R uses for packages, and keeps GNU R's results: whenever the native code meets a case it does not model, the call is re-run in GNU R ([ADR-0005](../docs/adr/0005-guarded-native-execution.md)).

Status: Phase 1, compiler slices 1 to 3: scalars and vectors with R's recycling, loops, indexing and logical masks, `mean`/`min`/`max`, and matrices, with `%*%`, `crossprod()` and `solve()` through R's own BLAS and LAPACK, and `runif()`, `rnorm()`, `sample()` from R's own generators. Speed and limits are measured in [bench/phase1/REPORT.md](../bench/phase1/REPORT.md).

## Install

```r
install.packages("arwad", repos = c("https://arwad.dev", getOption("repos")))
```

This package has all engines compiled and ready (ADR-0024). To work on arwad itself, install it from a clone of the repository; its engines are then built at their first call:

```r
install.packages("r", repos = NULL, type = "source")
```

Compilation, there and with `aw_compile()`, needs the `goose` executable ([releases](https://github.com/aardappel/goose/releases), v2026.3 or later) and R's package toolchain (Rtools on Windows). Point arwad at Goose with `options(arwad.goose = "/path/to/goose")` or the `ARWAD_GOOSE` environment variable; check with `aw_toolchain()`. Without Goose every function still runs, in GNU R.

## Use

```r
library(arwad)

collatz <- function(n) {
  steps <- 0L
  while (n != 1) {
    if (n %% 2 == 0) n <- n / 2 else n <- 3 * n + 1
    steps <- steps + 1L
  }
  steps
}

g <- aw_compile(collatz)
g(27)          # first call with a double argument builds the native unit
#> [1] 111
aw_explain(g)  # native or GNU R for each argument signature, and why
aw_source(g)   # the generated Goose
```

A function outside the subset comes back unchanged, with the reason:

```r
attr(aw_compile(function(x) paste(x, "!")), "arwad_fallback")
#> [1] "call to `paste` is not in subset v0: paste(x, \"!\")"
```

## Guarantees and limits

- Results, errors and warnings are GNU R's: the 201-function corpus in [`inst/corpus/`](inst/corpus/) is checked bit for bit (`identical(..., num.eq = FALSE)`), including `NA`, `NaN`, `-0` and visibility.
- The first call for each argument signature builds a native library (about 1 s on the Phase 0 laptop, after a one-off setup of about 8 s that learns R's compiler commands and builds the Goose runtime); later calls and later sessions reuse it from the cache in `tools::R_user_dir("arwad", "cache")`. Set `options(arwad.build = "shlib")` to build through `R CMD SHLIB` instead.
- Each call pays a dispatch cost of about 4.5 µs, so a function as small as a three-way `if` is slower than in R; the gain is in loops (11–33× against R's byte code in [the report](../bench/phase1/REPORT.md)).
- Arguments are evaluated on entry rather than lazily, and a running compiled loop cannot be interrupted.

## Experimental ordinal association audit

Use one prespecified pair of ordered items with one row per eligible record.
Include missing answers as ordinary `NA`. Higher levels must mean higher values.

```r
x <- ordered(rep(1:5, each = 100))
y <- x
y[1:10] <- NA
z <- aw_ordinal_items(x, y, errors = 5)
z[c("n", "missing", "diagnostic_outer", "diagnosis", "certified_errors")]
```

For counts use `aw_ordinal_audit(diag(100, 5), missing = 10, errors = 5)`.
The target is latent Kendall tau under continuous margins, fixed ordered
coarsening and independent identically distributed eligible records.
Support the error allowance with external checks. See
`?aw_ordinal_audit` for interpretation and limitations.

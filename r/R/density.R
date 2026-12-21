# Densities: dnorm(x, mean, sd, log) takes each value from GNU R's own C
# function (Rf_dnorm4 in R's API, the function R's vectorized dnorm() calls
# for every element), so densities are R's bit for bit on every platform,
# whatever the compiler does with floating-point contraction. x and mean may
# be vectors, recycled as R recycles them; sd and log must be single values.
# An NA or NaN argument (R's NA handling) and a NaN result (R warns "NaNs
# produced") are left to GNU R, and so are matrices (R keeps their attributes).
cx_dnorm <- function(cx, a, e) {
  m <- aw_match_args(a, c("x", "mean", "sd", "log"))
  if (is.null(m$x)) aw_unsupported("dnorm() without x", e)
  vals <- lapply(c("x", "mean", "sd"), function(nm) {
    if (is.null(m[[nm]])) return(aw_val(if (nm == "sd") "0x1p+0" else "0x0p+0", "dbl"))
    v <- aw_gen(cx, m[[nm]])
    if (v$type %in% c("null", "exit")) aw_unsupported("a dnorm() argument without a value", e)
    if (v$type == "lgl") aw_unsupported("a logical argument to dnorm() is left to R", e)
    if (v$kind == "m") aw_unsupported("dnorm() of a matrix is left to R, which keeps its attributes", e)
    v
  })
  if (vals[[3L]]$kind != "s") aw_unsupported("dnorm() with a vector of standard deviations is left to R", e)
  lg <- if (is.null(m$log)) "0" else cx_lgl(cx, cx_scalarize(cx, aw_gen(cx, m$log), e), e)
  cx_emit(cx, sprintf("if %s == na_i { %s }", lg, cx_bail(cx, "an NA log argument to dnorm()", e)))
  na <- cx_bail(cx, "an NA or NaN argument to dnorm() (R's NA handling)", e)
  nan <- cx_bail(cx, "NaNs produced by dnorm() (R warns)", e)
  one <- function(xs) {
    d <- lapply(xs, function(v) cx_as(cx, v, "dbl")$g)
    cx_emit(cx, sprintf("if aw_isnan(%s) || aw_isnan(%s) || aw_isnan(%s) { %s }", d[[1L]], d[[2L]], d[[3L]], na))
    t <- cx_tmp(cx)
    cx_emit(cx, sprintf("let %s: f64 = aw_r_dnorm4(%s, %s, %s, %s);", t, d[[1L]], d[[2L]], d[[3L]], lg))
    cx_emit(cx, sprintf("if aw_isnan(%s) { %s }", t, nan))
    aw_val(t, "dbl")
  }
  if (all(vapply(vals, function(v) v$kind == "s", logical(1)))) return(one(vals))
  cx_elementwise(cx, vals, "dbl", e, one)
}

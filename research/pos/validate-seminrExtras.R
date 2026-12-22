# One-off validation of aw_assess_pos_compare() against
# seminrExtras::assess_pos_compare() 1.0.4 (docs/adr/0015-pls-pos.md,
# decision 7), with the default search (ten random starts, up to 100
# iterations, every candidate case, seed 123), on two models: the ECSI model
# of seminrExtras' help pages for two and three segments, and the PLS-SEM
# Primer's corporate-reputation model (Mode B drivers, missing values replaced
# by the mean) for two. The objects, with the seminr models of the segments,
# the messages, the warnings and the random-number state must be identical;
# the run times are informal (one run each, development laptop), not a
# benchmark.
# Run from the repository root: Rscript research/pos/validate-seminrExtras.R
# (uses seminrExtras from D:/_caches/R-lib/seminrExtras when present). It writes
# research/pos/validate-seminrExtras.log.
lib <- "D:/_caches/R-lib/seminrExtras"
suppressPackageStartupMessages({
  if (dir.exists(lib)) library(seminrExtras, lib.loc = lib) else library(seminrExtras)
  library(seminr)
  library(arwad)
})
sink(file.path("research", "pos", "validate-seminrExtras.log"), split = TRUE)
cat("aw_assess_pos_compare() against seminrExtras::assess_pos_compare(), run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("R ", R.version$major, ".", R.version$minor, "; arwad ", as.character(packageVersion("arwad")), "; seminr ",
    as.character(packageVersion("seminr")), "; seminrExtras ", as.character(packageVersion("seminrExtras")), "\n", sep = "")

corp <- estimate_pls(corp_rep_data,
  constructs(
    composite("QUAL", multi_items("qual_", 1:8), weights = mode_B),
    composite("PERF", multi_items("perf_", 1:5), weights = mode_B),
    composite("CSOR", multi_items("csor_", 1:5), weights = mode_B),
    composite("ATTR", multi_items("attr_", 1:3), weights = mode_B),
    composite("COMP", multi_items("comp_", 1:3)),
    composite("LIKE", multi_items("like_", 1:3)),
    composite("CUSA", single_item("cusa")),
    composite("CUSL", multi_items("cusl_", 1:3))),
  relationships(
    paths(from = c("QUAL", "PERF", "CSOR", "ATTR"), to = c("COMP", "LIKE")),
    paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")),
    paths(from = "CUSA", to = "CUSL")),
  missing = mean_replacement, missing_value = "-99")
ecsi <- estimate_pls(mobi,
  constructs(
    composite("Image", multi_items("IMAG", 1:5)),
    composite("Expectation", multi_items("CUEX", 1:3)),
    composite("Value", multi_items("PERV", 1:2)),
    composite("Satisfaction", multi_items("CUSA", 1:3)),
    composite("Loyalty", multi_items("CUSL", 1:3))),
  relationships(
    paths(from = "Image", to = c("Expectation", "Satisfaction", "Loyalty")),
    paths(from = "Expectation", to = c("Value", "Satisfaction")),
    paths(from = "Value", to = "Satisfaction"),
    paths(from = "Satisfaction", to = "Loyalty")))

run <- function(f) {
  set.seed(1)
  w <- msg <- character()
  t0 <- proc.time()[["elapsed"]]
  v <- withCallingHandlers(f(), warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  }, message = function(c) {
    msg <<- c(msg, conditionMessage(c))
    invokeRestart("muffleMessage")
  })
  list(value = v, messages = msg, warnings = w, state = .Random.seed, seconds = proc.time()[["elapsed"]] - t0)
}

# Calls of the compiled kernel so far: one per segment estimated (a model with
# interaction terms needs two; there is none here).
estimated <- function() {
  capture.output(info <- aw_explain(arwad:::aw_pls_unit()))
  sum(info$calls)
}

# Builds the compiled kernel once, untimed.
invisible(aw_assess_pos(ecsi, nstart = 1, max_iter = 0))

ok <- TRUE
for (nm in c("ECSI", "corporate reputation")) {
  m <- if (nm == "ECSI") ecsi else corp
  Ks <- if (nm == "ECSI") 2:3 else 2
  n0 <- estimated()
  a <- run(function() aw_assess_pos_compare(m, K_range = Ks))
  n <- estimated() - n0
  r <- run(function() assess_pos_compare(m, K_range = Ks))
  parts <- c("value", "messages", "warnings", "state")
  same <- identical(a[parts], r[parts])
  ok <- ok && same
  cat(sprintf("\n%s (N = %d), K = %s, ten starts each: identical %s; %d segment estimations in the compiled kernel; seminrExtras %.0f s, Arwad %.0f s (informal)\n",
              nm, nrow(m$construct_scores), paste(Ks, collapse = " and "), same, n, r$seconds, a$seconds))
  print(format(a$value$fit_table, digits = 6), row.names = FALSE)
  for (s in a$value$solutions) {
    cat(sprintf("K = %d: segment sizes %s; the starts' objectives %s\n", s$K, paste(s$segment_sizes, collapse = ", "),
                paste(format(s$all_objectives, digits = 5), collapse = " ")))
    print(round(cbind(s$segment_rsquared, `full sample` = m$rSquared["Rsq", s$endogenous]), 3))
  }
}
cat("\nVERDICT:", if (ok) "PASS" else "FAIL", "\n")
sink()

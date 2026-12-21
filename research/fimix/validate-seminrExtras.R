# One-off validation of aw_assess_fimix_compare() against
# seminrExtras::assess_fimix_compare() 1.0.4 (docs/adr/0010-fimix-pls.md,
# decision 7), with the defaults (ten random starts, 5,000 iterations, seed
# 123) for two to five segments, on two models: the PLS-SEM Primer's
# corporate-reputation model (Mode B drivers, missing values replaced by the
# mean) and the ECSI model of seminrExtras' help page. The objects, warnings
# and random-number state must be identical, once Arwad's MDL5 (the
# literature's, 5 log(N) per parameter) is replaced by seminrExtras' (log(N) / 2
# per parameter; ADR-0010 decision 6); the run times are informal (one run
# each, development laptop), not a benchmark.
# Run from the repository root: Rscript research/fimix/validate-seminrExtras.R
# (uses seminrExtras from D:/_caches/R-lib/seminrExtras when present). It writes
# research/fimix/validate-seminrExtras.log.
lib <- "D:/_caches/R-lib/seminrExtras"
suppressPackageStartupMessages({
  if (dir.exists(lib)) library(seminrExtras, lib.loc = lib) else library(seminrExtras)
  library(seminr)
  library(arwad)
})
sink(file.path("research", "fimix", "validate-seminrExtras.log"), split = TRUE)
cat("aw_assess_fimix_compare() against seminrExtras::assess_fimix_compare(), run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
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
  w <- character()
  t0 <- proc.time()[["elapsed"]]
  v <- withCallingHandlers(f(), warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  list(value = v, warnings = w, state = .Random.seed, seconds = proc.time()[["elapsed"]] - t0)
}

# seminrExtras' MDL5 in place of Arwad's, in every solution and the table.
as_seminrExtras <- function(cmp) {
  se <- function(f) {
    f$info_criteria[["MDL5"]] <- -2 * f$log_likelihood + f$n_parameters * log(f$n_obs) / 2
    f
  }
  cmp$solutions <- lapply(cmp$solutions, se)
  for (s in cmp$solutions) cmp$fit_table$MDL5[cmp$fit_table$K == s$K] <- s$info_criteria[["MDL5"]]
  cmp
}

# Builds the compiled step once, untimed.
invisible(aw_assess_fimix(ecsi, K = 2, nstart = 1))

ok <- TRUE
for (nm in c("corporate reputation", "ECSI")) {
  m <- if (nm == "ECSI") ecsi else corp
  r <- run(function() assess_fimix_compare(m, K_range = 2:5))
  a <- run(function() aw_assess_fimix_compare(m, K_range = 2:5))
  a2 <- a
  a2$value <- as_seminrExtras(a$value)
  same <- identical(a2[c("value", "warnings", "state")], r[c("value", "warnings", "state")])
  ok <- ok && same
  cat(sprintf("\n%s (N = %d), K = 2 to 5, ten starts each: identical but for MDL5 %s; seminrExtras %.1f s, Arwad %.1f s (informal)\n",
              nm, nrow(m$construct_scores), same, r$seconds, a$seconds))
  print(format(a$value$fit_table, digits = 6), row.names = FALSE)
  cat("MDL5 in seminrExtras (log(N) / 2 per parameter):", format(r$value$fit_table$MDL5, digits = 6), "\n")
  cat("Segment sizes:\n")
  for (s in a$value$solutions) cat(sprintf("  K = %d: %s\n", s$K, paste(s$segment_sizes, collapse = ", ")))
}
cat("\nVERDICT:", if (ok) "PASS" else "FAIL", "\n")
sink()

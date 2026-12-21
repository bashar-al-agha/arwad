# One-off validation of aw_assess_cta() against seminrExtras::assess_cta() 1.0.4
# (docs/adr/0011-cta-pls.md, decision 7), with the defaults (5,000 bootstrap
# replicates, seed 123, alpha 0.05, Benjamini-Hochberg, borrowing), on two
# models: the PLS-SEM Primer's corporate-reputation model (Mode B drivers,
# missing values replaced by the mean) and the ECSI model of seminrExtras'
# help page. Both have only composites, so the objects, messages, warnings and
# random-number state must be identical; the run times are informal (one run
# each, development laptop), not a benchmark.
# Run from the repository root: Rscript research/cta/validate-seminrExtras.R
# (uses seminrExtras from D:/_caches/R-lib/seminrExtras when present). It writes
# research/cta/validate-seminrExtras.log.
lib <- "D:/_caches/R-lib/seminrExtras"
suppressPackageStartupMessages({
  if (dir.exists(lib)) library(seminrExtras, lib.loc = lib) else library(seminrExtras)
  library(seminr)
  library(arwad)
})
sink(file.path("research", "cta", "validate-seminrExtras.log"), split = TRUE)
cat("aw_assess_cta() against seminrExtras::assess_cta(), run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("R ", R.version$major, ".", R.version$minor, "; arwad ", as.character(packageVersion("arwad")), "; seminr ",
    as.character(packageVersion("seminr")), "; seminrExtras ", as.character(packageVersion("seminrExtras")), "\n", sep = "")

corp <- suppressMessages(estimate_pls(corp_rep_data,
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
  missing = mean_replacement, missing_value = "-99"))
ecsi <- suppressMessages(estimate_pls(mobi,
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
    paths(from = "Satisfaction", to = "Loyalty"))))

run <- function(f) {
  set.seed(1)
  msg <- character()
  w <- character()
  t0 <- proc.time()[["elapsed"]]
  v <- withCallingHandlers(f(),
    message = function(c) {
      msg <<- c(msg, conditionMessage(c))
      invokeRestart("muffleMessage")
    },
    warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    })
  list(value = v, messages = msg, warnings = w, state = .Random.seed, seconds = proc.time()[["elapsed"]] - t0)
}

# Builds the compiled bootstrap once, untimed.
invisible(suppressMessages(aw_assess_cta(ecsi, nboot = 20)))

ok <- TRUE
for (nm in c("corporate reputation", "ECSI")) {
  m <- if (nm == "ECSI") ecsi else corp
  a <- run(function() aw_assess_cta(m))
  r <- run(function() seminrExtras::assess_cta(m))
  same <- identical(a[c("value", "messages", "warnings", "state")], r[c("value", "messages", "warnings", "state")])
  ok <- ok && same
  cr <- a$value$construct_results
  cat(sprintf("\n%s model (N = %d): identical %s; Arwad %.2f s, seminrExtras %.2f s\n", nm, nrow(m$data), same,
              a$seconds, r$seconds))
  cat("  tested:", paste0(cr$Construct, " (", cr$Tetrads, " tetrads, ", cr$Significant, " significant)", collapse = "; "), "\n")
  cat("  skipped:", if (length(a$value$skipped)) paste(a$value$skipped, collapse = ", ") else "none", "\n")
  cat("  messages:", paste(trimws(a$messages), collapse = " | "), "\n")
}
cat("\nVERDICT:", if (ok) "PASS" else "FAIL", "\n")
sink()

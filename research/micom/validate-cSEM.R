# One-off validation of aw_test_micom() against cSEM::testMICOM() 0.6.1
# (docs/adr/0009-micom-and-mga.md, decision 6): the PLS-SEM Primer's
# corporate-reputation model (complete cases), standardized and sorted by
# group so that both packages compute the same statistics (decision 4a),
# 2,000 permutations each, each package with its own permutations. The
# observed statistics must agree within 1e-10; the p-values within Monte
# Carlo error (four standard errors of the difference of two independent
# estimates, plus 1/R). Run from the repository root:
#   Rscript research/micom/validate-cSEM.R
# It writes research/micom/validate-cSEM.log.
suppressPackageStartupMessages({
  library(seminr)
  library(cSEM)
  library(arwad)
})
log_file <- file.path("research", "micom", "validate-cSEM.log")
sink(log_file, split = TRUE)
cat("aw_test_micom() against cSEM::testMICOM(), run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("R", R.version$major, ".", R.version$minor, "; arwad ", as.character(packageVersion("arwad")), "; seminr ",
    as.character(packageVersion("seminr")), "; cSEM ", as.character(packageVersion("cSEM")), "\n", sep = "")
R <- 2000L
items <- c(paste0("comp_", 1:3), paste0("like_", 1:3), "cusa", paste0("cusl_", 1:3))
d <- as.data.frame(corp_rep_data)
d <- d[!apply(d[, items] == -99, 1L, any), c(items, "servicetype")]
d <- d[order(d$servicetype), ]
rownames(d) <- NULL
d[, items] <- scale(as.matrix(d[, items]))
cat(sprintf("Cases: %d (group 1: %d, group 2: %d); %d permutations each\n\n", nrow(d), sum(d$servicetype == 1),
            sum(d$servicetype == 2), R))
sm <- relationships(paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")), paths(from = "CUSA", to = "CUSL"))
model <- "
  CUSA ~ COMP + LIKE
  CUSL ~ COMP + LIKE + CUSA
  COMP <~ comp_1 + comp_2 + comp_3
  LIKE <~ like_1 + like_2 + like_3
  CUSA <~ cusa
  CUSL <~ cusl_1 + cusl_2 + cusl_3
"
ok <- TRUE
for (like_b in c(FALSE, TRUE)) {
  like <- if (like_b) composite("LIKE", multi_items("like_", 1:3), weights = mode_B) else composite("LIKE", multi_items("like_", 1:3))
  mm <- constructs(composite("COMP", multi_items("comp_", 1:3)), like, composite("CUSA", single_item("cusa")),
                   composite("CUSL", multi_items("cusl_", 1:3)))
  m <- suppressMessages(estimate_pls(d, mm, sm, maxIt = 5000, stopCriterion = 13))
  t0 <- proc.time()[["elapsed"]]
  a <- aw_test_micom(m, d$servicetype == 1, nperm = R, seed = 2026)
  ta <- proc.time()[["elapsed"]] - t0
  fit <- csem(.data = d, .model = model, .id = "servicetype", .tolerance = 1e-13, .iter_max = 5000,
              .PLS_modes = list(COMP = "modeA", LIKE = if (like_b) "modeB" else "modeA", CUSA = "modeA", CUSL = "modeA"))
  set.seed(1)
  t0 <- proc.time()[["elapsed"]]
  b <- testMICOM(fit, .R = R, .seed = 2026, .verbose = FALSE)
  tb <- proc.time()[["elapsed"]] - t0
  cons <- a$step2$construct
  stat <- data.frame(
    construct = rep(cons, 3L), statistic = rep(c("c", "mean difference", "log variance ratio"), each = length(cons)),
    arwad = c(a$step2$c, a$step3$mean_diff, a$step3$logvar_ratio),
    cSEM = c(b$Step2$Test_statistic[["1_2"]][cons], b$Step3$Mean$Test_statistic[["1_2"]][cons],
             b$Step3$Var$Test_statistic[["1_2"]][cons]),
    p_arwad = c(a$step2$p_value, a$step3$mean_p, a$step3$logvar_p),
    p_cSEM = c(b$Step2$P_value$none[["1_2"]][cons], b$Step3$Mean$P_value$none[["1_2"]][cons],
               b$Step3$Var$P_value$none[["1_2"]][cons]))
  stat$abs_diff <- abs(stat$arwad - stat$cSEM)
  pbar <- (stat$p_arwad + stat$p_cSEM) / 2
  stat$p_bound <- 4 * sqrt(2 * pbar * (1 - pbar) / R) + 1 / R
  stat$p_ok <- abs(stat$p_arwad - stat$p_cSEM) <= stat$p_bound
  cat(sprintf("Model with LIKE as Mode %s: aw_test_micom() %.1f s (native %s), cSEM::testMICOM() %.1f s\n",
              if (like_b) "B" else "A", ta, a$native, tb))
  print(format(stat, digits = 6), row.names = FALSE)
  ok <- ok && max(stat$abs_diff) < 1e-10 && all(stat$p_ok)
  cat(sprintf("Largest |difference| of the statistics: %.2e; p-values within their bounds: %s\n\n",
              max(stat$abs_diff), all(stat$p_ok)))
}
cat("RESULT:", if (ok) "PASS" else "FAIL", "\n")
sink()

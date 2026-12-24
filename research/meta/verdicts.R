# What does aw_meta() say about the conclusion? Simulated meta-analyses with a mean effect that
# is found in none, most or nearly all of them: how often is an effect shown, and how often does
# the verdict say that this is the same with other choices, that it needs all of the studies, that
# the evidence is weaker with another choice, or that the conclusion depends on the choice?
#   Rscript research/meta/verdicts.R      (SERIES=100 in the environment: series per line)
library(arwad)
R <- as.integer(Sys.getenv("SERIES", "100"))
args <- commandArgs(TRUE)
cat("In percent of ", R, " simulated meta-analyses: an effect is shown; of those with an effect shown, the conclusion\nis the same, needs all of the studies, has weaker evidence, or depends on the choice; the same for those without\n\n", sep = "")
for (k in c(5, 8, 12, 25)) for (ratio in c(0, 1)) for (size in c(0, 2.8, 4.5)) {
  set.seed(k + 100 * size)
  v <- exp(seq(-1, 1, length.out = k)) / 50
  tau2 <- ratio * mean(v)
  mean <- size / sqrt(sum(1 / (v + tau2)))
  r <- vapply(seq_len(R), function(i) {
    a <- aw_meta(data.frame(effect = rnorm(k, mean, sqrt(v + tau2)), variance = v), B = 999)
    all <- any(grepl("needs all of the studies", a$verdict))
    c(a$estimates$p.value < 0.05, if (all) 2 else c(yes = 1, weaker = 3, no = 4)[[a$conclusion$holds[["mean"]]]])
  }, numeric(2))
  part <- function(z) if (length(z)) paste(sprintf("%3.0f", 100 * tabulate(z, 4) / length(z)), collapse = " / ") else "                -"
  cat(sprintf("%2d studies, tau2 %d, mean effect %.1f standard errors: shown %3.0f; then the same / all / weaker / no %s; otherwise %s\n", k, ratio, size, 100 * mean(r[1, ]), part(r[2, r[1, ] == 1]), part(r[2, r[1, ] == 0])))
}

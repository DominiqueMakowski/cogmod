# A fit under the package's default prior on sigmabias, normal(-1.5, 1.5) on its
# logit, against the recovery study's fit of the same cell reweighted to it:
# does reweighting give the posterior, and does the sampler behave under the
# prior it was not run with? The new fits come from fit_cell.R with
# ST_PRIOR=default (its header has the call). Run from the package root:
#
#   Rscript benchmarks/ddm7/hpc/check_default.R [directory with the new fits]
a <- commandArgs(TRUE); new <- if (length(a)) a[1] else "benchmarks/ddm7/results/default_prior"
old <- "benchmarks/ddm7/results/recovery"
wq <- function(x, w, p) { o <- order(x); stats::approx(cumsum(w[o]) - w[o] / 2, x[o], p, rule = 2, ties = "ordered")$y }
for (f in list.files(new, "^draws_.*rds$")) {
  n <- readRDS(file.path(new, f)); o <- readRDS(file.path(old, f))
  l <- stats::qlogis(o$draws[, "sigmabias"])
  w <- exp(stats::dnorm(l, -1.5, 1.5, log = TRUE) - stats::dnorm(l, 0, 1.5, log = TRUE)); w <- w / sum(w)
  k <- intersect(c("sigmabias", "ndt", "bias", "sigmandt", "sigmadrift"), colnames(n$draws))
  q <- function(d, w) t(sapply(k, function(v) wq(d[, v], w, c(.025, .5, .975))))
  cat(sprintf("\n== cell %d: %s, %d trials, true sigmabias %.1f, seed %d\n", n$cell$idx, n$cell$design,
              n$cell$trials, n$cell$sigmabias, n$cell$seed))
  x <- data.frame(n$truth[k], q(n$draws, rep(1 / nrow(n$draws), nrow(n$draws))), q(o$draws, w))
  names(x) <- c("truth", "fit_2.5", "fit_50", "fit_97.5", "reweighted_2.5", "reweighted_50", "reweighted_97.5")
  print(round(x, 3))
  cat(sprintf("under the default: %d divergent, %.0f leapfrog steps per draw, largest Rhat %.3f, %.0f effective draws of sigmabias, %.0f s in the chains\n",
              n$cell$divergent, n$cell$leapfrog, n$cell$max_rhat, n$cell$ess_sigmabias, n$cell$chain_s))
  cat(sprintf("the study's fit:   %d divergent, %.0f leapfrog steps per draw, largest Rhat %.3f, %.0f effective draws of sigmabias (%.0f once reweighted)\n",
              o$cell$divergent, o$cell$leapfrog, o$cell$max_rhat, o$cell$ess_sigmabias, o$cell$ess_sigmabias / sum(w^2) / length(l)))
}

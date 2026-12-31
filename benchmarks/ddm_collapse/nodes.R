# Do the package's per-trial sigmandt rules (7 or 13 nodes over log decision
# time, `.ddm_st0_rule_stan()`) still hold with a linear collapse? R only, about
# 20 s, from the repository root:
#
#   Rscript benchmarks/ddm_collapse/nodes.R
#
# Reference: the same average with 200 nodes and a cutoff of 40 instead of 16.
# Half the draws are placed around the meeting point 1 / g, where it is hardest.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("benchmarks/ddm_collapse/density.R")
# cogmod_ddm_st0_half(), for a window of st0 seconds that ends at t
half <- function(t, z, st0, dead) {
  c <- z^2 / 2
  if (t - st0 > 1e-15 * t && (t - st0) * (max(1.5 * t, c) + dead * t) > c * t) return(-.5 * log1p(-st0 / t))
  if (c > 1.5 * t) return(.5 * log1p(dead * t / c))
  .5 * (log(2 * (1.5 + dead) * t) - 2 * log(z))
}
# cap: end the window at the meeting point rather than at t
avg <- function(t, v, a, w, g, sv, st0, cap, ref = FALSE) {
  top <- if (cap) min(t, 1 / g) else t
  s0 <- st0 - (t - top)
  if (s0 <= 0) return(-Inf)
  h <- half(top, a * (1 - w), s0, if (ref) 40 else 16)
  q <- gl(if (ref) 200 else if (h < .7) 7 else 13)
  u <- top * exp(h * (q$nodes - 1))
  l <- lc_ld(u, v, a, w, g, 1, sv) + log(u) + log(q$weights)
  max(l) + log(sum(exp(l - max(l)))) + log(h / st0)
}
set.seed(1); n <- 12000
d <- data.frame(v = rnorm(n, 0, 2.5), a = runif(n, .6, 2.5), w = runif(n, .25, .75), sv = runif(n, 0, 1.5),
                st0 = exp(runif(n, log(.02), log(.4))), g = runif(n, .02, 1), t = exp(runif(n, log(.05), log(3))))
near <- seq_len(n / 2); d$g[near] <- runif(n / 2, .3, 1); d$t[near] <- runif(n / 2, .8, 1.2) / d$g[near]
f <- function(cap, ref = FALSE) mapply(avg, d$t, d$v, d$a, d$w, d$g, d$sv, d$st0, MoreArgs = list(cap = cap, ref = ref))
ref <- f(TRUE, TRUE); keep <- is.finite(ref) & ref > -12
left <- cut(1 - d$g * d$t, c(-Inf, 0, .05, .2, .5, 1), c("past the meeting point", "0-0.05", "0.05-0.2", "0.2-0.5", "0.5-1"))
for (cap in c(TRUE, FALSE)) {
  err <- abs(f(cap) - ref)
  cat(sprintf("\nerror of the log density, window %s at the meeting point\n", if (cap) "capped" else "not capped"))
  print(do.call(rbind, lapply(split(err[keep], left[keep]), function(e)
    data.frame(trials = length(e), worst = signif(max(e), 2), q99 = signif(quantile(e, .99), 2), above_1e5 = sum(e > 1e-5)))))
}

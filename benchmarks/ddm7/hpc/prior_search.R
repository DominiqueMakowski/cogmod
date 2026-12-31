# A wider look than priors.R at the prior on sigmabias: the recovery fits
# (normal(0, 1.5) on its logit) reweighted to a grid of candidates, for the
# `link` row (normal on the logit) and the `nat` row (beta on the parameter).
# For each, by kind of data set and true sigmabias: the mean of its estimates,
# the mean error of `ndt` and `bias`, and how often 95% intervals cover. Run from
# the package root:
#
#   Rscript benchmarks/ddm7/hpc/prior_search.R [smallest effective sample size, default 100]
#
# A candidate can be no wider than the prior of the fits: its weights would grow
# without bound in the tails. Data sets left with fewer effective draws than the
# threshold are dropped and counted (`out`).
a <- commandArgs(TRUE); least <- if (length(a)) as.numeric(a[1]) else 100
F <- lapply(list.files("benchmarks/ddm7/results/recovery", "^draws_.*rds$", full.names = TRUE), readRDS)
nrm <- function(m, s) list(name = sprintf("normal(%g, %g)", m, s), ld = function(l) stats::dnorm(l, m, s, log = TRUE),
                           q = stats::plogis(stats::qnorm(c(.025, .5, .975), m, s)))
# a beta on the parameter, as a density of its logit
bet <- function(a, b) list(name = sprintf("beta(%g, %g)", a, b),
                           ld = function(l) { p <- stats::plogis(l); stats::dbeta(p, a, b, log = TRUE) + log(p) + log1p(-p) },
                           q = stats::qbeta(c(.025, .5, .975), a, b))
P <- c(list(nrm(-2, 1), nrm(-2, 1.5), nrm(-1.5, 1), nrm(-1.5, 1.25), nrm(-1.5, 1.5), nrm(-1, 1), nrm(-1, 1.25),
            nrm(-1, 1.5), nrm(-0.5, 1), nrm(-0.5, 1.5), nrm(0, 1.5)),
       list(bet(1, 5), bet(1, 3), bet(1.5, 4.5), bet(1.5, 3.5), bet(2, 4)))
wq <- function(x, w, p) { o <- order(x); stats::approx(cumsum(w[o]) - w[o] / 2, x[o], p, rule = 2, ties = "ordered")$y }
r <- do.call(rbind, lapply(F, function(z) { l <- stats::qlogis(z$draws[, "sigmabias"]); do.call(rbind, lapply(P, function(p) {
  w <- exp(p$ld(l) - stats::dnorm(l, 0, 1.5, log = TRUE)); w <- w / sum(w)
  k <- intersect(c("sigmabias", "ndt", "bias"), colnames(z$draws)); q <- sapply(k, function(v) wq(z$draws[, v], w, c(.025, .5, .975))); t <- z$truth[k]
  g <- function(v, f) if (v %in% k) f(v) else NA
  cov <- function(v) q[1, v] <= t[[v]] & q[3, v] >= t[[v]]; err <- function(v) q[2, v] - t[[v]]
  data.frame(z$cell[c("design", "trials", "sigmabias")], prior = p$name, ess = z$cell$ess_sigmabias / sum(w^2) / length(l),
    sb = q[2, "sigmabias"], lo_sb = q[1, "sigmabias"], c_sb = cov("sigmabias"), c_ndt = cov("ndt"), c_bias = g("bias", cov),
    e_ndt = 1000 * err("ndt"), e_bias = g("bias", err)) })) }))
r$prior <- factor(r$prior, vapply(P, `[[`, "", "name")); r$ok <- r$ess >= least
r$size <- ifelse(r$design == "onedrift", "1 drift, 1000", paste(ifelse(r$design == "people", "people,", "varied,"), r$trials))
r$size <- factor(r$size, c("1 drift, 1000", "varied, 1000", "varied, 4000", "people, 4000"))

cat("The candidates: 2.5%, 50% and 97.5% of sigmabias under each\n")
print(data.frame(prior = levels(r$prior), t(sapply(P, function(p) round(p$q, 2)))), row.names = FALSE)
tri <- function(x, d) paste(formatC(x, format = "f", digits = d, width = 5 + d), collapse = " ")
for (s in levels(r$size)) {
  cat("\n==", s, "trials. Three numbers are for a true sigmabias of 0, 0.3 and 0.6.\n")
  x <- r[r$size == s, ]
  print(do.call(rbind, lapply(split(x, x$prior), function(z) { k <- z[z$ok, ]; by3 <- function(v, f) vapply(c(0, .3, .6), function(t) f(v[k$sigmabias == t]), 0)
    m <- function(v) mean(v, na.rm = TRUE); n <- nrow(k)
    data.frame(prior = z$prior[1], out = sum(!z$ok), estimate = tri(by3(k$sb, m), 2), ndt_ms = tri(by3(k$e_ndt, m), 0),
      bias = if (all(is.na(k$e_bias))) "-" else tri(by3(k$e_bias, m), 3),
      covers_sb = sprintf("%d/%d", sum(k$c_sb[k$sigmabias > 0]), sum(k$sigmabias > 0)),
      covers_ndt = sprintf("%d/%d", sum(k$c_ndt), n), covers_bias = sprintf("%d/%d", sum(k$c_bias, na.rm = TRUE), sum(!is.na(k$c_bias))),
      # a true 0 whose interval excludes 0.2, and a true 0.6 whose interval does
      false_0.2 = sum(k$lo_sb[k$sigmabias == 0] > .2), found_0.6 = sprintf("%d/%d", sum(k$lo_sb[k$sigmabias == .6] > .2), sum(k$sigmabias == .6))) })),
    row.names = FALSE)
}
cat("\n== In one line each: the largest mean error of ndt (ms) over the three true values, by kind of data set\n")
w <- do.call(rbind, lapply(split(r[r$ok, ], r$prior[r$ok]), function(z) {
  f <- function(s) { y <- z[z$size == s, ]; max(abs(vapply(c(0, .3, .6), function(t) mean(y$e_ndt[y$sigmabias == t]), 0))) }
  data.frame(prior = z$prior[1], t(round(vapply(levels(r$size), f, 0), 0)), out = sum(!r$ok[r$prior == z$prior[1]]), check.names = FALSE) }))
print(w, row.names = FALSE)

# The decision-making article's data: the profile log-likelihood over sigmabias
# (article_data.R, the table in ../README.md) times each prior. A profile, not a
# marginal likelihood: good for how far the prior moves the estimate, no more.
sb <- c(0, .1, .2, .3, .35, .45, .6, .8); ll <- c(0, .1, .5, .9, 1.0, .4, -4.5, -24.9)
prof <- stats::splinefun(sb, ll, method = "natural"); g <- seq(1e-4, .95, length.out = 2e5)
cat("\n== The article's data: sigmabias from the profile times each prior (median, 95%)\n")
print(data.frame(prior = levels(r$prior), t(sapply(P, function(p) {
  d <- exp(p$ld(stats::qlogis(g)) - log(g) - log1p(-g) + prof(g)); cs <- cumsum(d) / sum(d)
  round(c(median = g[which(cs >= .5)[1]], lower = g[which(cs >= .025)[1]], upper = g[which(cs >= .975)[1]]), 2) }))), row.names = FALSE)

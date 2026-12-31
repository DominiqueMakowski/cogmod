# Which prior on logit(sigmabias)? The recovery fits (normal(0, 1.5)) reweighted to
# a few candidates: how often the 95% intervals of sigmabias, ndt and bias cover the
# truth, and the error of their medians. Run from the package root:
#
#   Rscript benchmarks/ddm7/hpc/priors.R [smallest effective sample size, default 100]
#
# Data sets whose reweighted draws fall below that size are left out and counted.
a <- commandArgs(TRUE); least <- if (length(a)) as.numeric(a[1]) else 100
F <- lapply(list.files("benchmarks/ddm7/results/recovery", "^draws_.*rds$", full.names = TRUE), readRDS)
P <- list(c(-2, 1), c(-2, 1.5), c(-1, 1), c(-1, 1.5), c(0, 1.5))
wq <- function(x, w, p) { o <- order(x); stats::approx(cumsum(w[o]) - w[o] / 2, x[o], p, rule = 2, ties = "ordered")$y }
r <- do.call(rbind, lapply(F, function(z) { l <- stats::qlogis(z$draws[, "sigmabias"]); do.call(rbind, lapply(P, function(p) {
  w <- exp(stats::dnorm(l, p[1], p[2], log = TRUE) - stats::dnorm(l, 0, 1.5, log = TRUE)); w <- w / sum(w)
  k <- intersect(c("sigmabias", "ndt", "bias"), colnames(z$draws)); q <- sapply(k, function(v) wq(z$draws[, v], w, c(.025, .5, .975))); t <- z$truth[k]
  g <- function(v, f) if (v %in% k) f(v) else NA
  cov <- function(v) q[1, v] <= t[[v]] & q[3, v] >= t[[v]]; err <- function(v) q[2, v] - t[[v]]
  data.frame(z$cell[c("design", "trials", "sigmabias")], prior = sprintf("normal(%g, %g)", p[1], p[2]), ess = z$cell$ess_sigmabias / sum(w^2) / length(l),
    c_sb = cov("sigmabias"), c_ndt = cov("ndt"), c_bias = g("bias", cov), e_sb = err("sigmabias"), e_ndt = 1000 * err("ndt"), e_bias = g("bias", err)) })) }))
r$prior <- factor(r$prior, unique(r$prior)); r$ok <- r$ess >= least
r$size <- ifelse(r$design == "onedrift", "1 drift, 1000", paste(ifelse(r$design == "people", "people,", "varied,"), r$trials))
for (s in unique(r$size)) { cat("\n==", s, "trials: covered / data sets kept, then mean error\n")
  x <- r[r$size == s, ]; print(do.call(rbind, lapply(split(x, list(x$prior, x$sigmabias), lex.order = FALSE), function(z) { k <- z[z$ok, ]; m <- function(v, d) round(mean(v, na.rm = TRUE), d)
    n <- function(v) sprintf("%d/%d", sum(v, na.rm = TRUE), sum(!is.na(v)))
    data.frame(true = z$sigmabias[1], prior = z$prior[1], left_out = sum(!z$ok), sigmabias = if (z$sigmabias[1] > 0) n(k$c_sb) else "-", ndt = n(k$c_ndt), bias = n(k$c_bias),
      err_sigmabias = m(k$e_sb, 2), err_ndt_ms = m(k$e_ndt, 0), err_bias = m(k$e_bias, 3)) })), row.names = FALSE) }

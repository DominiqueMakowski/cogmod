# Both ranges open: one time grid shared by the start nodes (laid out for the
# start node nearest the boundary) against a grid per start node. R only.
#
#   Rscript benchmarks/ddm_sigmandt/shared_grid.R plan|tests|prior
suppressMessages(pkgload::load_all(".", quiet = TRUE)); ns <- asNamespace("cogmod")
which_g <- commandArgs(TRUE)[1]
gl <- ns$.gauss_legendre; lf <- ns$.ddm_lfpt; lae <- ns$.log_add_exp
both <- function(d, K, M, dead, common, trim = 0) with(d, {
  up <- k == 1; vv <- ifelse(up, -v, v); wl <- ifelse(up, 1 - w, w); sw <- sb * 2 * pmin(w, 1 - w)
  lo <- wl - sw / 2; hi <- wl + sw / 2
  # trim: stop the start range where the exponent at u = t is `trim` below its best
  if (trim > 0) hi <- pmin(hi, (pmax(a * lo, abs(v) * t) + sqrt(2 * trim * t * (1 + sv^2 * t))) / a)
  qk <- gl(K); qm <- gl(M); out <- rep(-Inf, length(t))
  hh <- function(wx) { cc <- (a * wx)^2 / 2; cut <- cc / (pmax(1.5, cc / t) + dead); ifelse(t - st0 > cut, -log1p(-pmin(st0 / t, 1 - 1e-15)), log(t) - log(cut)) / 2 }
  h0 <- hh(lo + (hi - lo) * (1 + qk$nodes[1]) / 2)
  for (i in seq_len(K)) { wi <- lo + (hi - lo) * (1 + qk$nodes[i]) / 2; h <- if (common) h0 else hh(wi)
    for (j in seq_len(M)) { g <- h * (qm$nodes[j] - 1); out <- lae(out, log(qk$weights[i] / 2) + log(qm$weights[j]) + g + lf(t * exp(g), vv, a, wi, sv) + log(h * t / st0)) } }
  out + log((hi - lo) / sw) })
ref <- function(d) { d$i <- seq_len(nrow(d)); out <- numeric(nrow(d))
  for (z in split(d, (d$i - 1) %/% 700)) out[z$i] <- ns$.ddm_ldens_var(with(z, list(t = t, drift = v, boundary = a, bias = w, response = k, sigmadrift = sv, sigmabias = sb, sigmandt = st0)), nodes = 30); out }
set.seed(3); n <- 2500
d <- switch(which_g,
  plan = expand.grid(t = c(.03, .06, .1, .2, .3, .7, 1.5), v = c(-3, 1, 3), a = c(.8, 1.3, 2), w = c(.25, .5, .75), sv = c(0, 1), st0 = c(.03, .08, .15, .3), sb = c(.3, .7), k = 0),
  tests = rbind(expand.grid(t = c(.02, .1, .25, .35, .5, .8, 1.2), v = c(-1.5, .8), a = c(.6, 1.2, 2), w = c(.05, .3, .5, .7, .95), sv = c(0, .8), st0 = .08, sb = .5, k = 0:1), expand.grid(t = c(.025, .16, .2), v = .5, a = .5, w = c(.1, .3), sv = c(0, .3), st0 = c(.16, .2), sb = .5, k = 0:1)),
  prior = data.frame(t = exp(runif(n, log(.02), log(2.5))), v = rnorm(n, 0, 2.5), a = log1p(exp(rnorm(n, 1, .7))), w = plogis(rnorm(n, 0, .5)), sv = log1p(exp(rnorm(n, 0, 1))), st0 = exp(rnorm(n, -3, 1)), sb = plogis(rnorm(n, -2, 1)), k = rbinom(n, 1, .5)))
r <- ref(d); ok <- is.finite(r) & r > -12
for (z in list(c(11, 13, 16, 0, 0), c(11, 11, 14, 0, 0), c(9, 13, 16, 0, 0), c(9, 13, 16, 0, 16), c(7, 13, 16, 0, 16), c(9, 11, 14, 0, 14), c(11, 13, 16, 1, 0), c(11, 13, 14, 1, 0), c(9, 13, 14, 1, 14), c(9, 15, 16, 1, 16), c(11, 15, 16, 1, 0), c(11, 17, 16, 1, 0))) {
  e <- abs(both(d, z[1], z[2], z[3], z[4] == 1, z[5]) - r)[ok]
  cat(sprintf("%-5s %2dx%2d dead %d %-7s trim %2d: max %.0e  99.9%% %.0e  99%% %.0e  >1e-5: %d of %d\n", which_g, z[1], z[2], z[3], if (z[4] == 1) "common" else "own", z[5], max(e), quantile(e, .999), quantile(e, .99), sum(e > 1e-5), length(e))) }

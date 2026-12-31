# Is the linear-collapse density right? Against 1e6 simulated trials.
# And what does it report when the truth is no collapse but a sigmandt range?
#
#   Rscript benchmarks/ddm_collapse/check.R

suppressMessages(pkgload::load_all(".", quiet = TRUE)); source("benchmarks/ddm_collapse/density.R")
# Euler paths are exact for constant drift; crossings between steps are caught with the
# Brownian-bridge crossing probability against a (locally linear) boundary
sim <- function(n, v, a, w, bf, h = .002, tmax = 2) { x <- rep((w - .5) * a, n); rt <- rep(NA_real_, n); up <- rep(NA, n); id <- seq_len(n); t <- 0
  while (t < tmax && length(id)) { b0 <- bf(t); b1 <- bf(t + h); y <- x + v * h + sqrt(h) * rnorm(length(x))
    pu <- ifelse(y >= b1, 1, exp(-2 * pmax(b0 - x, 0) * pmax(b1 - y, 0) / h)); pl <- ifelse(y <= -b1, 1, exp(-2 * pmax(x + b0, 0) * pmax(y + b1, 0) / h))
    hu <- runif(length(x)) < pu; hl <- !hu & runif(length(x)) < pl; hit <- hu | hl
    rt[id[hit]] <- t + h / 2; up[id[hit]] <- hu[hit]; x <- y[!hit]; id <- id[!hit]; t <- t + h }
  list(rt = rt, up = up) }
set.seed(3); n <- 1e6; br <- seq(0, 1.8, .15)
for (p in list(c(2, 1.4, .5, .4), c(1, 2, .35, .45))) { a <- p[2]; g <- p[4]
  s <- sim(n, p[1], a, p[3], function(t) a / 2 * (1 - g * t))
  F <- function(k, u) integrate(function(t) exp(lc_ld(t, p[1], a, p[3], g, k)), 1e-6, u, rel.tol = 1e-8, subdivisions = 500)$value
  for (k in 1:0) { obs <- sapply(br[-1], function(u) sum(s$up == (k == 1) & s$rt <= u, na.rm = TRUE)) / n; ex <- sapply(br[-1], function(u) F(k, u))
    cat(sprintf("v %g a %g w %.2f g %.2f, bound %d: max |simulated - exact| CDF %.5f (MC 2 SE %.5f); P %.4f vs %.4f\n", p[1], a, p[3], g, k, max(abs(obs - ex)), 2 * sqrt(max(ex * (1 - ex)) / n), tail(obs, 1), tail(ex, 1))) } }


dt <- .004; tt <- seq(.004, 3, dt); vs <- c(1.2, 2, 2.8)
dens <- function(v, a, w, ndt, g) { td <- tt - ndt; i <- td > 1e-3; o <- matrix(0, length(tt), 2); for (k in 1:2) o[i, k] <- exp(lc_ld(td[i], v, a, w, g, 2 - k)); o }
q <- cogmod:::.gauss_legendre(60)
cat("True collapse is ZERO; the data only have a uniform non-decision range. Best fit without that range:\n")
for (a in c(1, 1.5)) for (st in c(.05, .1, .2)) {
  P <- lapply(vs, function(v) Reduce(`+`, Map(function(x, w) w / 2 * dens(v, a, .5, .25 + st * (x + 1) / 2, 0), q$nodes, q$weights)))
  kl <- function(z, g) { s <- mean(mapply(function(p, v) { Q <- dens(v, exp(z[4]), plogis(z[5]), z[6], g); i <- p > 1e-8; sum(p[i] * log(p[i] / pmax(Q[i], 1e-300))) * dt }, P, z[1:3])); if (is.finite(s)) s else 1e3 }
  s0 <- c(vs, log(a), 0, .27); f0 <- nlminb(s0, function(z) kl(z, 0)); f1 <- nlminb(c(f0$par, .1), function(z) kl(z[1:6], z[7]))
  cat(sprintf("boundary %.1f, ndt range %.2f s: estimated collapse %.2f/s, gaining %.1f log units per 1000 trials\n", a, st, f1$par[7], 1000 * (f0$objective - f1$objective))) }

# Which scale to put the sigmandt nodes on: y = (c / u)^p, p -> 0 being log u.
# Error against .ddm_ldens_var() at 40+ nodes, R only, 15 s.
#
#   Rscript benchmarks/ddm_sigmandt/scale.R
suppressMessages(pkgload::load_all(".", quiet = TRUE)); ns <- asNamespace("cogmod")
gl <- ns$.gauss_legendre; lf <- ns$.ddm_lfpt; lae <- ns$.log_add_exp
r_p <- function(d, N, dead, p) with(d, {
  up <- k == 1; vv <- ifelse(up, -v, v); wl <- ifelse(up, 1 - w, w)
  q <- gl(N); cc <- (a * wl)^2 / 2; x0 <- cc / t                 # exponent at u = t
  x1 <- pmin(ifelse(st0 < t, cc / pmax(t - st0, 1e-300), Inf), pmax(1.5, x0) + dead)   # at the lower end
  out <- rep(-Inf, length(t))
  if (p == 0) { half <- log(x1 / x0) / 2
    for (j in seq_len(N)) { h <- half * (q$nodes[j] - 1); out <- lae(out, log(q$weights[j] * half) + h + log(t) + lf(t * exp(h), vv, a, wl, sv)) }
  } else { y0 <- x0^p; half <- (x1^p - y0) / 2
    for (j in seq_len(N)) { y <- y0 + half * (1 + q$nodes[j]); u <- cc / y^(1 / p); out <- lae(out, log(q$weights[j] * half) + log(u / (p * y)) + lf(u, vv, a, wl, sv)) } }
  out - log(st0) })
ref <- function(d) { d$i <- seq_len(nrow(d)); out <- numeric(nrow(d))
  for (z in split(d, (d$i - 1) %/% 1500)) out[z$i] <- ns$.ddm_ldens_var(with(z, list(t = t, drift = v, boundary = a, bias = w, response = k, sigmadrift = sv, sigmabias = 0 * t, sigmandt = st0)), nodes = 40); out }
G <- list()
G$plan <- expand.grid(t = c(.03, .06, .1, .2, .3, .45, .7, 1.5, 2.5), v = c(-3, -1, 1, 3), a = c(.8, 1.3, 2), w = c(.25, .5, .75), sv = c(0, 1), st0 = c(1e-6, .03, .08, .15, .3), k = 0)
G$tests <- rbind(expand.grid(t = c(.02, .1, .25, .35, .5, .8, 1.2, 3.85), v = c(-1.5, 0, .8), a = c(.6, 1.2, 2), w = c(.05, .3, .5, .7, .95), sv = c(0, .8), st0 = .08, k = 0:1),
  expand.grid(t = c(.025, .16, .2), v = .5, a = .5, w = c(.1, .3), sv = c(0, .3), st0 = c(.16, .2), k = 0:1))
set.seed(3); n <- 8000
G$random <- data.frame(t = exp(runif(n, log(.02), log(4))), v = rnorm(n, 0, 2.5), a = exp(rnorm(n, .3, .35)), w = plogis(rnorm(n, 0, .8)), sv = abs(rnorm(n, 0, .8)), st0 = exp(rnorm(n, -2.7, 1)), k = rbinom(n, 1, .5))
R <- lapply(G, ref)
cat(sprintf("%-10s", "p/N/dead"), sprintf("%-26s", paste(names(G), "max / 99.9% / 99%")), "\n")
for (p in c(0, .125, .25, 1/3, .5)) for (N in c(7, 9, 11, 13)) for (dead in c(12, 14, 16)) {
  s <- vapply(names(G), function(g) { ok <- is.finite(R[[g]]) & R[[g]] > -12; e <- abs(r_p(G[[g]], N, dead, p) - R[[g]])[ok]; sprintf("%.0e / %.0e / %.0e", max(e), quantile(e, .999), quantile(e, .99)) }, "")
  cat(sprintf("%.3f %2d %2d  ", p, N, dead), sprintf("%-26s", s), "\n") }

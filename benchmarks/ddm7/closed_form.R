# Fernandez (2026): start-point average of the DDM-5 density, exact in the small-time half
# (normal CDFs only, no Faddeeva), a few Gauss-Legendre nodes in the
# large-time half. How many terms / nodes does 1e-5 (and 1e-9) need?
# R only, 10 s:  Rscript benchmarks/ddm7/closed_form.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
ns <- asNamespace("cogmod")

# lower-level: distance z = a * wl to the boundary hit, drift v towards it.
# integral over z in [z1, z2] of
#   (z + c) exp(-(z + c)^2 / (2 t) + (s22 z^2 + 2 v z - v^2 t) / (2 d)), c = 2 k a
# is a normal moment with mean m = v t - c d, variance V = t d, and
# prefactor exp(G), G = -v c + s22 c^2 / 2.
small_exact <- function(t, a, w, v, sv, sw, ks) {
  wl <- 1 - w
  z1 <- a * (wl - sw / 2); z2 <- a * (wl + sw / 2)
  s22 <- sv^2; d <- 1 + s22 * t; V <- t * d; rV <- sqrt(V)
  tot <- 0
  for (k in ks) {
    c <- 2 * k * a
    m <- v * t - c * d
    G <- -v * c + s22 * c^2 / 2
    b1 <- (z1 - m) / rV; b2 <- (z2 - m) / rV
    e1 <- exp(G - b1^2 / 2); e2 <- exp(G - b2^2 / 2)
    up <- exp(G + pnorm(b1, lower.tail = FALSE, log.p = TRUE)) -
          exp(G + pnorm(b2, lower.tail = FALSE, log.p = TRUE))
    lo <- exp(G + pnorm(b2, log.p = TRUE)) - exp(G + pnorm(b1, log.p = TRUE))
    D <- ifelse(b1 > 0, up, lo)
    tot <- tot + V * (e1 - e2) + t * (v - c * s22) * sqrt(2 * pi * V) * D
  }
  log(tot) - log(z2 - z1) - 0.5 * log(2 * pi) - 1.5 * log(t) - 0.5 * log(d)
}
large_nodes <- function(t, a, w, v, sv, sw, n, K = 6) {
  q <- ns$.gauss_legendre(n); d <- 1 + sv^2 * t; u <- t / a^2
  acc <- 0
  for (i in seq_len(n)) {
    wl <- (1 - w) + sw / 2 * q$nodes[i]; z <- a * wl
    s <- 0; for (k in 1:K) s <- s + k * sin(k * pi * wl) * exp(-(k^2 - 1) * pi^2 * u / 2)
    acc <- acc + q$weights[i] / 2 * s * exp((sv^2 * z^2 + 2 * v * z - v^2 * t) / (2 * d))
  }
  log(acc) + log(pi) - 2 * log(a) - pi^2 * u / 2 - 0.5 * log(d)
}

set.seed(1); N <- 20000
g <- data.frame(a = exp(runif(N, log(0.4), log(4))), w = runif(N, .03, .97),
                v = rnorm(N, 0, 3), sv = ifelse(runif(N) < .3, 0, exp(rnorm(N, -.5, 1))),
                sb = runif(N, .02, .999), t = exp(runif(N, log(.02), log(5))))
g$sw <- g$sb * pmin(2 * g$w, 2 * (1 - g$w))
# reference: 200 start nodes over the package's own 1e-12 DDM-5 density
q <- ns$.gauss_legendre(200)
ref <- 0
f <- function(w_i) with(g, ns$.ddm_ldens_var(list(t = t, drift = v, boundary = a, bias = w_i,
  response = rep(1, N), sigmadrift = sv, sigmabias = rep(0, N), sigmandt = rep(0, N))))
for (i in seq_along(q$nodes)) ref <- ref + q$weights[i] / 2 * exp(f(g$w + g$sw / 2 * q$nodes[i]))
g$ref <- log(ref); g$u <- g$t / g$a^2
ok <- is.finite(g$ref) & g$ref > -12
cat("cells above -12:", sum(ok), "\n\nsmall-time half, exact:\n")
rep_err <- function(e) sprintf("med %.0e  99%% %.0e  max %.0e  >1e-5: %d of %d", median(e), quantile(e, .99), max(e), sum(!(e <= 1e-5)), length(e))
for (us in c(.203, .35, .5)) for (ks in list(c(0, -1, 1), c(0, -1, 1, -2), c(0, -1, 1, -2, 2))) {
  i <- ok & g$u < us
  e <- abs(with(g[i, ], small_exact(t, a, w, v, sv, sw, ks)) - g$ref[i]); e[is.na(e)] <- Inf
  cat(sprintf("  switch %.3f  %d terms  %s\n", us, length(ks), rep_err(e)))
}
cat("\ncurrent rule (11 start nodes) on the same small-time cells:\n")
q11 <- ns$.gauss_legendre(11); r11 <- 0
for (i in 1:11) r11 <- r11 + q11$weights[i] / 2 * exp(f(g$w + g$sw / 2 * q11$nodes[i]))
i <- ok & g$u < .35; cat("  ", rep_err(abs(log(r11) - g$ref)[i]), "\n")
cat("\nlarge-time half, nodes:\n")
for (us in c(.203, .35, .5)) for (n in c(3, 5, 6, 7, 9, 11)) {
  i <- ok & g$u >= us
  e <- abs(with(g[i, ], large_nodes(t, a, w, v, sv, sw, n)) - g$ref[i]); e[is.na(e)] <- Inf
  cat(sprintf("  switch %.3f  %2d nodes  %s\n", us, n, rep_err(e)))
}

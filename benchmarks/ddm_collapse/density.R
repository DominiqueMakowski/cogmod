# DDM densities with a linear collapse (exact) and with one mid-trial change of
# drift or collapse rate (quadrature). Prototypes, built on the package's own
# .ddm_lfpt0(). Sourced by the other scripts here; the maths is in PLAN.md.
#
# lc_ld(t, v, a, w, g, k, sv): log density at decision time t, at the upper
# (k = 1) or lower (k = 0) bound; g is the collapse rate, the share of the
# starting width lost per second.
# x is measured from the midpoint; half-width b(t) = (a / 2)(1 - g t).
logdrift <- function(D, t, v, sv = 0) { s2 <- sv^2
  (s2 * D^2 + 2 * v * D - v^2 * t) / (2 * (1 + s2 * t)) - .5 * log1p(s2 * t) }
# LINEAR collapse, exact: x -> x / (1 - g t), t -> t / (1 - g t) maps the converging
# lines onto constant ones and Brownian motion onto itself up to an explicit factor
lc_ld <- function(t, v, a, w, g, k, sv = 0) {
  b <- a / 2; x0 <- (w - .5) * a; c <- 1 - g * t; s <- ifelse(c > 0, t / c, NA)
  wl <- if (k == 1) 1 - w else w
  out <- cogmod:::.ddm_lfpt0(s / a^2, rep_len(wl, length(t)), rep_len(1 - wl, length(t))) - 2 * log(a) -
    1.5 * log(pmax(c, 1e-300)) + g * (b^2 * c - x0^2) / 2 + logdrift((if (k == 1) b else -b) * c - x0, t, v, sv)
  out[is.na(s) | is.nan(out)] <- -Inf; out
}
# driftless transition density between constant absorbing bounds 0 and a
trans <- function(X, X0, s, a) {
  if (s / a^2 < .2) { r <- 0; for (k in -3:3) r <- r + dnorm(X - X0 + 2 * k * a, 0, sqrt(s)) - dnorm(X + X0 + 2 * k * a, 0, sqrt(s)); r }
  else { r <- 0; for (n in 1:10) r <- r + sin(n * pi * X / a) * sin(n * pi * X0 / a) * exp(-(n * pi / a)^2 * s / 2); 2 * r / a }
}
gl <- local({ mem <- list(); function(n) { k <- as.character(n); if (is.null(mem[[k]])) mem[[k]] <<- cogmod:::.gauss_legendre(n); mem[[k]] } })
# TWO stages: drift v[1], collapse g[1] until t1, then drift v[2], collapse g2 relative to the width at t1
two_ld <- function(t, v, a, w, g, t1, k, N = 16, L = 7) {
  out <- lc_ld(t, v[1], a, w, g[1], k); q <- gl(N); late <- which(t > t1)
  b <- a / 2; x0 <- (w - .5) * a; c1 <- 1 - g[1] * t1; b1 <- b * c1
  sgn <- if (k == 1) 1 else -1
  for (i in late) {
    tau <- t[i] - t1; top <- min(2 * b1, max(0, sgn * v[2]) * tau + L * sqrt(tau))
    y <- top * (q$nodes + 1) / 2; x <- sgn * (b1 - y)            # distance from the bound that is hit
    lp <- log(pmax(trans(x / c1 + b, x0 + b, t1 / c1, a), 0)) - .5 * log(c1) + g[1] * (x^2 / c1 - x0^2) / 2 + logdrift(x - x0, t1, v[1])
    lf <- lc_ld_x(tau, v[2], b1, x, g[2], k)
    out[i] <- log(sum(q$weights * exp(lp + lf)) * top / 2)
  }
  out
}
lc_ld_x <- function(t, v, b, x0, g, k) { a <- 2 * b; w <- x0 / a + .5; c <- 1 - g * t
  wl <- if (k == 1) 1 - w else w
  cogmod:::.ddm_lfpt0(rep(t / c / a^2, length(w)), wl, 1 - wl) - 2 * log(a) - 1.5 * log(c) + g * (b^2 * c - x0^2) / 2 +
    logdrift((if (k == 1) b else -b) * c - x0, t, v) }

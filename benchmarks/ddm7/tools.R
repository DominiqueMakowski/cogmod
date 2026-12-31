# Helpers for nodes.R. Start-point average of the DDM-5 density, R side: exact below the switch,
# Gauss-Legendre above it. Everything vectorised over cells; log scale.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
ns <- asNamespace("cogmod")
# drop: leave out an image term once its size relative to the leading one,
# exp(-2 (1 -+ wl) / u), is below exp(-drop); Inf keeps them all
avg <- function(t, a, wl, v, sv, sw, us = .35, ks = c(0, -1, 1, -2, 2), n = 11, drop = Inf) {
  N <- length(t); z1 <- a * (wl - sw / 2); z2 <- a * (wl + sw / 2); u <- t / a^2
  s22 <- sv^2; d <- 1 + s22 * t; V <- t * d; rV <- sqrt(V); out <- rep(-Inf, N); lp <- function(x) pnorm(x, log.p = TRUE)
  i <- which(u < us)
  if (length(i)) { T <- t[i]; A <- a[i]; Z1 <- z1[i]; Z2 <- z2[i]; vv <- v[i]; S2 <- s22[i]; D <- d[i]; VV <- V[i]; R <- rV[i]
    x1 <- (Z1 - vv * T) / R; x2 <- (Z2 - vv * T) / R; lead <- ifelse(x1 > 0, -x1^2 / 2, ifelse(x2 < 0, -x2^2 / 2, 0)); tot <- 0
    for (k in ks) { c <- 2 * k * A; m <- vv * T - c * D; G <- -vv * c + S2 * c^2 / 2 - lead; b1 <- (Z1 - m) / R; b2 <- (Z2 - m) / R
      P <- ifelse(b1 > 0, exp(G + lp(-b1)) - exp(G + lp(-b2)), exp(G + lp(b2)) - exp(G + lp(b1)))
      x <- VV * (exp(G - b1^2 / 2) - exp(G - b2^2 / 2)) + T * (vv - c * S2) * R * sqrt(2 * pi) * P
      gone <- if (k == -1) 2 * (1 - Z2 / A) / u[i] > drop else if (k == 1) 2 * (1 + Z1 / A) / u[i] > drop else rep(FALSE, length(i))
      tot <- tot + ifelse(gone, 0, x) }
    out[i] <- suppressWarnings(log(pmax(tot, 0))) + lead - log(Z2 - Z1) - .5 * log(2 * pi) - 1.5 * log(T) - .5 * log(D) }
  i <- which(u >= us)
  if (length(i)) { q <- ns$.gauss_legendre(n); acc <- 0; U <- u[i]
    for (j in seq_len(n)) { y <- wl[i] + sw[i] / 2 * q$nodes[j]; z <- a[i] * y; s <- 0; for (k in 1:6) s <- s + k * sin(k * pi * y) * exp(-(k^2 - 1) * pi^2 * U / 2)
      acc <- acc + q$weights[j] / 2 * pmax(s, 0) * exp((s22[i] * z^2 + 2 * v[i] * z) / (2 * d[i]) - v[i]^2 * t[i] / (2 * d[i])) }
    out[i] <- log(acc) + log(pi) - 2 * log(a[i]) - pi^2 * U / 2 - .5 * log(d[i]) }
  out }
GK <- local({ x <- c(0.991455371120812639206854697526329, 0.949107912342758524526189684047851, 0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144691693270, 0.405845151377397166906606412076961, 0.207784955007898467600689403773245, 0)
  k <- c(0.022935322010529224963732008058970, 0.063092092629978553290700663189204, 0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014, 0.204432940075298892414161999234649, 0.209482141084727828012999174891714)
  g <- c(0.129484966168869693270611432679082, 0.279705391489276667901467771423780, 0.381830050505118944950369775488975, 0.417959183673469387755102040816327)
  X <- c(-x, rev(x[-8])); K <- c(k, rev(k[-8])); G <- numeric(15); G[c(2, 4, 6, 8, 10, 12, 14)] <- c(g, rev(g[-4]))
  stopifnot(abs(sum(K * X^22) - 2 / 23) < 1e-14, abs(sum(G * X^12) - 2 / 13) < 1e-14)
  list(x = X, k = K, g = G) })
half <- function(t, z, st0, dead = 16) { c <- z^2 / 2; cut <- c / (pmax(1.5, c / t) + dead); ifelse(t - st0 > cut, -log1p(-pmin(st0 / t, 1 - 1e-15)), log(t) - log(cut)) / 2 }
lsumexp <- function(M) { m <- do.call(pmax, as.data.frame(M)); m + log(rowSums(exp(M - ifelse(is.finite(m), m, 0)))) }
# average over both ranges with nodes x and weights w (length(x) time nodes)
both <- function(d, x, w, h, ...) { M <- vapply(seq_along(x), function(j) { g <- h * (x[j] - 1)
    if (w[j] == 0) rep(-Inf, nrow(d)) else log(w[j]) + g + avg(d$t * exp(g), d$a, d$wl, d$vv, d$sv, d$sw, ...) }, numeric(nrow(d)))
  lsumexp(M) + log(h * d$t / d$st0) }
cells <- function(n, seed) { set.seed(seed)
  d <- data.frame(t = exp(runif(n, log(.02), log(3))), vv = rnorm(n, 0, 2.5), a = log1p(exp(rnorm(n, 1, .8))), wl = plogis(rnorm(n, 0, .7)), sv = log1p(exp(rnorm(n, 0, 1))) * rbinom(n, 1, .8),
                  st0 = exp(rnorm(n, -2.5, 1)), sb = plogis(rnorm(n, -1.5, 1.3)))
  d$sw <- d$sb * 2 * pmin(d$wl, 1 - d$wl); d$z1 <- d$a * (d$wl - d$sw / 2); d }
show <- function(e) sprintf("max %.0e  99.9%% %.0e  99%% %.0e  >1e-5: %d of %d", max(e), quantile(e, .999), quantile(e, .99), sum(!(e <= 1e-5)), length(e))

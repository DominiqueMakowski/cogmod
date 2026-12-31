# How many nodes does a trial need? Four parts, each under half a minute, R only:
#   1  candidate rule sets: expected evaluations per trial at 18 settings
#   2  the same sets: error on prior-like cells
#   3  start nodes against the spread x of the log density over the start range
#   4  time nodes against the half-length h of the log-time range
#
#   for p in 1 2 3 4; do Rscript benchmarks/ddm7/nodes.R $p & done; wait
source("benchmarks/ddm7/tools.R"); gl <- ns$.gauss_legendre; part <- commandArgs(TRUE)[1]
D <- list(`5x7/7x11/11x15` = list(c(5,7,1,.7), c(7,11,4,1.6), c(11,15)), `5x7/7x9/11x15` = list(c(5,7,1,.7), c(7,9,4,1.2), c(11,15)), `5x7/7x9/11x13` = list(c(5,7,1,.7), c(7,9,4,1.2), c(11,13)),
          `5x7/7x11/11x13` = list(c(5,7,1,.7), c(7,11,4,1.6), c(11,13)), `5x7/11x15` = list(c(5,7,1,.7), c(11,15)), `5x7/9x11/11x15` = list(c(5,7,1,.7), c(9,11,6,1.6), c(11,15)), `7x7/7x11/11x15` = list(c(7,7,4,.7), c(7,11,4,1.6), c(11,15)))
xf <- function(t, a, z0, H, v, s22, st0) { te <- pmin(t, pmax(t - st0, z0^2 / 3)); d <- 1 + s22 * te; ifelse(te < .35 * a^2, abs(v - z0 / te) + H / te, abs(v + s22 * z0) + s22 * H) * H / d }
pick <- function(ds, x, h) { r <- rep(length(ds), length(x)); for (i in rev(seq_len(length(ds) - 1))) r[x < ds[[i]][3] & h < ds[[i]][4]] <- i; r }
if (part == "1") { set.seed(3); P <- expand.grid(st0 = c(.05, .12, .25), sb = c(.1, .3, .6), a = c(1, 1.5)); O <- NULL
  for (i in seq_len(nrow(P))) { p <- P[i, ]; r <- rcogmod_ddm(4000, 2, p$a, .5, .25, sigmadrift = .6, sigmabias = p$sb, sigmandt = p$st0); t <- r$rt - .25; k <- t > 0; t <- t[k]; v <- ifelse(r$response[k] == 1, 2, -2); z0 <- p$a / 2; H <- .5 * p$a * p$sb
    x <- xf(t, p$a, z0, H, v, .36, p$st0); h <- half(t, z0 - H, p$st0); O <- rbind(O, sapply(D, function(ds) mean(sapply(ds, function(z) z[1] * z[2])[pick(ds, x, h)]))) }
  print(cbind(P, round(O))[c(1:18), ], row.names = FALSE); cat("mean evaluations (165 now):\n"); print(round(colMeans(O), 1))
} else if (part == "2") { d <- cells(9000, 21); q <- ns$.gauss_legendre(40); ref <- both(d, q$nodes, q$weights, half(d$t, d$z1, d$st0, 25)); ok <- is.finite(ref) & ref > -12; h <- half(d$t, d$z1, d$st0); x <- xf(d$t, d$a, d$a * d$wl, d$a * d$sw / 2, d$vv, d$sv^2, d$st0)
  gls <- function(t, n) { q <- ns$.gauss_legendre(n); lsumexp(vapply(seq_len(n), function(j) log(q$weights[j] / 2) + ns$.ddm_lfpt(t, -d$vv, d$a, d$wl + d$sw / 2 * q$nodes[j], d$sv), numeric(nrow(d)))) }
  rule <- function(K, M) { qt <- ns$.gauss_legendre(M); lsumexp(vapply(seq_len(M), function(j) { g <- h * (qt$nodes[j] - 1); log(qt$weights[j]) + g + gls(d$t * exp(g), K) }, numeric(nrow(d)))) + log(h * d$t / d$st0) }
  rs <- unique(do.call(rbind, lapply(D, function(ds) t(sapply(ds, function(z) z[1:2]))))); E <- apply(rs, 1, function(z) abs(rule(z[1], z[2]) - ref)); colnames(E) <- paste0(rs[, 1], "x", rs[, 2])
  cat(sprintf("%-16s %s\n", "11x15 always", show(E[ok, "11x15"])))
  for (n in names(D)) { ds <- D[[n]]; e <- E[cbind(seq_len(nrow(d)), match(sapply(ds, function(z) paste0(z[1], "x", z[2])), colnames(E))[pick(ds, x, h)])][ok]; cat(sprintf("%-16s %s\n", n, show(e))) } } else if (part == "3") { d <- cells(40000, 7)
# nodes over the start point at a decision time t (per cell), log average
gls <- function(t, n) { q <- gl(n); lsumexp(vapply(seq_len(n), function(j) log(q$weights[j] / 2) + ns$.ddm_lfpt(t, -d$vv, d$a, d$wl + d$sw / 2 * q$nodes[j], d$sv), numeric(nrow(d)))) }
# spread of the log density over the start range at time te: slope and curvature times the half-width
crit <- function(te) { H <- d$a * d$sw / 2; z0 <- d$a * d$wl; D <- 1 + d$sv^2 * te; u <- te / d$a^2; fast <- u < .35
  list(fast = fast, s = ifelse(fast, abs(d$vv / D - z0 / (te * D)) * H, abs(d$vv + d$sv^2 * z0) / D * H), k = ifelse(fast, H^2 / (te * D), d$sv^2 * H^2 / D)) }
  ref <- avg(d$t, d$a, d$wl, d$vv, d$sv, d$sw); ok <- is.finite(ref) & ref > -12; cr <- crit(d$t); x <- cr$s + cr$k
  E <- sapply(c(3, 5, 7, 9, 11), function(n) abs(gls(d$t, n) - ref)[ok]); colnames(E) <- paste0("GL", c(3, 5, 7, 9, 11))
  g <- cut(x[ok], c(0, .1, .25, .5, 1, 1.5, 2, 3, 4, 6, 10, 1e9), include.lowest = TRUE)
  for (f in c(TRUE, FALSE)) { i <- cr$fast[ok] == f; cat("\nstart range alone,", if (f) "fast half" else "slow half", " largest error by slope + curvature:\n"); print(cbind(n = as.integer(table(g[i])), signif(sapply(colnames(E), function(k) tapply(E[i, k], g[i], max)), 1))) }
} else { d <- cells(12000, 5); gl <- ns$.gauss_legendre; q60 <- gl(60)
hh <- function(d, D) half(d$t, d$z1, d$st0, D); h25 <- hh(d, 25); ref <- both(d, q60$nodes, q60$weights, h25)
ok <- is.finite(ref) & ref > -12; d <- d[ok, ]; ref <- ref[ok]; h <- hh(d, 16)
cat("cells", nrow(d), "\n\nerror by rule and half-length h of the log-time range (dead 16):\n")
br <- c(0, .05, .1, .2, .3, .4, .6, .8, 1.2, 1.6, 2.5, 9); g <- cut(h, br)
E <- list(); for (n in c(5, 7, 9, 11, 13, 15)) { q <- gl(n); E[[paste0("GL", n)]] <- abs(both(d, q$nodes, q$weights, h) - ref) }
E$K15 <- abs(both(d, GK$x, GK$k, h) - ref)
print(cbind(n = as.integer(table(g)), signif(sapply(E, function(e) tapply(e, g, max)), 1)))
for (s in c(.3, .4, .5, .6, .8)) cat(sprintf("G7 below h = %.1f, K15 above: %s\n", s, show(ifelse(h < s, E$GL7, E$K15))))
cat("dead 14 / 16 / 18 with K15:", sapply(c(14, 16, 18), function(D) show(abs(both(d, GK$x, GK$k, hh(d, D)) - ref))), sep = "\n  ") }

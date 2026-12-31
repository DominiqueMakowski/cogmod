# Accuracy of a fixed-node average of the DDM-5 density over sigmandt and
# sigmabias, against the same rule at 60-120 nodes. About 20 s, no Stan.
#
#   Rscript benchmarks/ddm_sigmandt/nodes.R
suppressMessages(pkgload::load_all(".", quiet = TRUE)); ns <- asNamespace("cogmod")
qd <- function(t, v, a, w, sw, st0, sv, Nw, Nt, dead) {          # lower bound, vectorised; sw absolute, st0 in s
  n <- length(t); gw <- if (Nw > 1) ns$.gauss_legendre(Nw) else list(nodes = 0, weights = 2); gt <- if (Nt > 1) ns$.gauss_legendre(Nt) else NULL
  out <- rep(-Inf, n); ae <- ns$.log_add_exp
  for (i in seq_along(gw$nodes)) { wi <- w + sw / 2 * gw$nodes[i]; lw <- log(gw$weights[i] / 2)
    if (is.null(gt)) { out <- ae(out, lw + ns$.ddm_lfpt(t, v, a, wi, sv)); next }
    cc <- a^2 * wi^2 / 2; cut <- cc / (pmax(1.5, cc / t) + dead); full <- t - st0 > cut
    half <- ifelse(full, -log1p(-pmin(st0 / t, 1 - 1e-12)), log(t) - log(cut)) / 2
    for (j in seq_along(gt$nodes)) { s <- log(t) + half * (gt$nodes[j] - 1); out <- ae(out, lw + log(gt$weights[j]) + log(half) - log(st0) + s + ns$.ddm_lfpt(exp(s), v, a, wi, sv)) } }
  out }
g <- expand.grid(t = c(.03, .06, .1, .15, .2, .3, .45, .7, 1, 1.5, 2.5), v = c(-3, -1, 1, 3), a = c(.8, 1.3, 2), w = c(.25, .5, .75), sv = c(0, 1), st0 = c(1e-6, .03, .08, .15, .3), sb = c(0, .3, .7))
g$sw <- g$sb * 2 * pmin(g$w, 1 - g$w)
f <- function(d, Nw, Nt, dead) with(d, qd(t, v, a, w, sw, st0, sv, Nw, Nt, dead))
rep_ <- function(lab, d, ref, cfg) { k <- is.finite(ref) & ref > -12; cat("\n", lab, "- cells:", sum(k), "\n")
  for (z in cfg) { e <- abs(f(d, z[1], z[2], z[3]) - ref)[k]; cat(sprintf("  w nodes %2d, t nodes %2d, dead %2d: max %.0e  99%% %.0e  median %.0e\n", z[1], z[2], z[3], max(e), quantile(e, .99), median(e))) } }
D1 <- g[g$sb == 0, ]; nr <- nrow(D1); ra <- f(D1, 1, 120, 30)
cat("reference check, 120 vs 200 nodes:", signif(max(abs(ra - f(D1, 1, 200, 30))[ra > -12]), 2), " vs package rule:",
    signif(max(abs(ra - ns$.ddm_ldens_var(with(D1, list(t = t, drift = v, boundary = a, bias = w, response = rep(0, nr), sigmadrift = sv, sigmabias = rep(0, nr), sigmandt = st0))))[ra > -12]), 2), "\n")
rep_("sigmandt only", D1, ra, unlist(lapply(c(8, 12, 16, 25), function(dd) lapply(c(5, 7, 9, 11, 15), function(N) c(1, N, dd))), FALSE))
b <- g[g$st0 == .03 & g$sb > 0, ]; rb <- f(b, 80, 1, 0); rep_("sigmabias only", b, rb, lapply(c(3, 5, 7, 9, 11, 15), function(N) c(N, 1, 0)))
d <- g[g$sb > 0 & g$st0 > .01, ]; rd <- f(d, 30, 60, 30); rep_("both", d, rd, list(c(5, 7, 12), c(7, 9, 12), c(7, 11, 16), c(9, 11, 16), c(11, 15, 16)))

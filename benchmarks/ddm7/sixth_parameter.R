# Which 6th parameter is worth freeing? Maximum likelihood per participant and
# condition on the words of rtdists::speed_acc (17 x 2 cells, about 480 trials
# each), for the DDM-5 (sigmadrift), the DDM-5 plus sigmabias, plus sigmandt,
# and the DDM-7. The outlier rate is free in every model. One line per cell:
#   condition, id, n, gain over the DDM-5 of sigmabias / sigmandt / both, then
#   sigmabias and sigmandt in their 6-parameter models and in the DDM-7
#
#   Rscript benchmarks/ddm7/sixth_parameter.R <job> <jobs>          jobs 0 .. jobs - 1; 34 is one cell each, 30-90 s
#   Rscript benchmarks/ddm7/sixth_parameter.R <job> <jobs> <trials> simulated instead: sigmabias 0.6, sigmandt
#                                                                   0.12 s or both are real (job modulo 3)
suppressMessages(pkgload::load_all(".", quiet = TRUE)); ns <- asNamespace("cogmod")
arg <- commandArgs(TRUE); job <- as.integer(arg[1]); jobs <- as.integer(arg[2])
if (length(arg) > 2) { # simulated: which range is real, how many trials
  set.seed(100 + job); truth <- rep(c("sigmabias", "sigmandt", "both"), length.out = 24)[job + 1]; n <- as.integer(arg[3])
  s <- rcogmod_ddm(n, rep(c(1.2, 2.4), length.out = n), 1.3, .5, .25, sigmadrift = .6, sigmabias = if (truth == "sigmandt") 0 else .6, sigmandt = if (truth == "sigmabias") 0 else .12)
  d <- data.frame(rt = s$rt, response = ifelse(s$response == 1, "word", "nonword"), fr = rep(1:2, length.out = n), condition = paste0("true_", truth), id = job)
  cells <- unique(d[c("condition", "id")])
} else {
  data(speed_acc, package = "rtdists")
  d <- droplevels(subset(speed_acc, !censor & stim_cat == "word" & response %in% c("word", "nonword")))
  d$fr <- as.integer(factor(sub("nw_", "", d$frequency)))
  cells <- unique(d[c("condition", "id")]); cells <- cells[order(cells$condition, cells$id), ]
  cells <- cells[(seq_len(nrow(cells)) - 1) %% jobs == job, ]
}
gl <- ns$.gauss_legendre
for (r in seq_len(nrow(cells))) {
  z <- d[d$id == cells$id[r] & d$condition == cells$condition[r], ]; L <- max(z$fr); n <- nrow(z)
  up <- z$response == "word"; hn <- stats::dnorm(z$rt, 0, .2) * 2
  # K start nodes x M time nodes on the log time scale, over the package's own
  # DDM-5 density (.ddm_lfpt(): lower boundary, drift away from it)
  nll <- function(p, K = 5, M = 7) {
    g <- function(k, f) if (k %in% names(p)) f(p[[k]]) else 0
    a <- exp(p[["a"]]); w <- stats::plogis(p[["w"]]); t <- z$rt - exp(p[["ndt"]]); po <- stats::plogis(p[["po"]])
    sv <- g("sv", exp); st <- g("st", exp); sw <- g("sz", stats::plogis) * 2 * min(w, 1 - w)
    ok <- t > 1e-4; tt <- t[ok]; m <- length(tt); den <- numeric(n)
    if (m) {
      wl <- ifelse(up[ok], 1 - w, w); v <- ifelse(up[ok], -1, 1) * p[z$fr[ok]]
      qs <- if (sw > 0) gl(K) else list(nodes = 0, weights = 2)
      qt <- if (st > 0) gl(M) else list(nodes = 0, weights = 2)
      if (st > 0) { cc <- (a * (wl - sw / 2))^2 / 2; cut <- cc / (pmax(1.5, cc / tt) + 16)
        h <- ifelse(tt - st > cut, -log1p(-pmin(st / tt, 1 - 1e-15)), log(tt) - log(cut)) / 2 }
      acc <- numeric(m)
      for (j in seq_along(qt$nodes)) { u <- if (st > 0) tt * exp(h * (qt$nodes[j] - 1)) else tt
        jac <- if (st > 0) qt$weights[j] * h * u / st else 1
        for (i in seq_along(qs$nodes)) acc <- acc + jac * qs$weights[i] / 2 * exp(ns$.ddm_lfpt(u, v, rep(a, m), wl + sw / 2 * qs$nodes[i], rep(sv, m))) }
      den[ok] <- acc
    }
    ll <- sum(log((1 - po) * den + po * hn))
    if (is.finite(ll)) -ll - stats::dnorm(p[["po"]], -5, 1.5, log = TRUE) else 1e6
  }
  fit <- function(...) { f <- lapply(list(...), function(s) stats::nlminb(s, nll, control = list(iter.max = 80, rel.tol = 1e-8)))
    best <- f[[which.min(vapply(f, `[[`, 0, "objective"))]]; best$objective <- nll(best$par, 11, 15); best }
  b <- c(stats::setNames(rep(2, L), paste0("v", 1:L)), a = log(1.2), w = 0, ndt = log(.9 * stats::quantile(z$rt, .02, names = FALSE)), po = -4.5)
  f5 <- fit(c(b, sv = log(.5)), c(b, sv = log(1.5)))
  lo <- f5$par; lo["ndt"] <- log(max(.05, exp(lo[["ndt"]]) - .06))
  # small ranges are starts too, so that a 6-parameter model can fall back on the DDM-5
  fz <- fit(c(f5$par, sz = -1), c(f5$par, sz = 1), c(f5$par, sz = -4))
  ft <- fit(c(lo, st = log(.12)), c(f5$par, st = log(.02)))
  f7 <- fit(c(ft$par, sz = -1), c(ft$par, sz = 1), c(ft$par, sz = -4), c(fz$par, st = log(.05)))
  cat(sprintf("%s,%s,%d,%.2f,%.2f,%.2f,%.3f,%.3f,%.3f,%.3f\n", cells$condition[r], cells$id[r], n, f5$objective - fz$objective, f5$objective - ft$objective, f5$objective - f7$objective,
              stats::plogis(fz$par[["sz"]]), exp(ft$par[["st"]]), stats::plogis(f7$par[["sz"]]), exp(f7$par[["st"]])))
}

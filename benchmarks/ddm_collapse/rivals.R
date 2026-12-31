# Does a collapse earn its place on real data, against sigmabias (sz), sigmandt
# (st) and sigmadrift (sv)? Maximum likelihood per participant on the words of
# rtdists::speed_acc, 9 x 17 nodes for the comparison itself. One condition is
# split over 12 processes; each prints one line per participant:
#   condition, id, gain over DDM-4 of collapse / sz / st / all three,
#   gain of collapse on top of all three, rate, rate on top, outlier rate
#
#   for k in $(seq 0 11); do Rscript benchmarks/ddm_collapse/rivals.R $k speed & done; wait
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("benchmarks/ddm_collapse/density.R")

arg <- as.integer(commandArgs(TRUE)[1])
data(speed_acc, package = "rtdists"); d <- droplevels(subset(speed_acc, !censor & stim_cat == "word" & response %in% c("word", "nonword")))
d$fr <- as.integer(factor(sub("nw_", "", d$frequency))); cells <- unique(d[c("condition", "id")]); cells <- cells[order(cells$condition, cells$id), ]
cells <- cells[cells$condition == commandArgs(TRUE)[2], ]; cells <- cells[seq_len(nrow(cells)) %% 12 == arg, ]
for (r in seq_len(nrow(cells))) { z <- d[d$id == cells$id[r] & d$condition == cells$condition[r], ]; L <- max(z$fr); up <- z$response == "word"
  grp <- split(seq_len(nrow(z)), interaction(z$fr, up, drop = TRUE))
  # outlier rate free in EVERY model; sz = start range (proportion of a), st = non-decision range (s)
  sg <- ifelse(up, 1, -1); hn <- dnorm(z$rt, 0, .2); n <- nrow(z)
  nll <- function(p, ns = 5, nt = 7) { has <- function(m) m %in% names(p); g <- if (has("g")) p[["g"]] else 0; po <- plogis(p[["po"]]); a <- exp(p[["a"]]); w <- plogis(p[["w"]]); ndt <- exp(p[["ndt"]])
    if (1 - g * (max(z$rt) - ndt) < 1e-3) return(1e6)
    sz <- if (has("sz")) plogis(p[["sz"]]) * 2 * min(w, 1 - w) else 0; st <- if (has("st")) exp(p[["st"]]) else 0; sv <- if (has("sv")) exp(p[["sv"]]) else 0
    Qs <- cogmod:::.gauss_legendre(ns); Qt <- cogmod:::.gauss_legendre(nt)
    ws <- if (sz > 0) w + sz / 2 * Qs$nodes else w; qw <- if (sz > 0) Qs$weights / 2 else 1; ts <- if (st > 0) st * (Qt$nodes + 1) / 2 else 0; qt <- if (st > 0) Qt$weights / 2 else 1
    G <- expand.grid(i = seq_len(n), j = seq_along(ws), m = seq_along(ts)); td <- z$rt[G$i] - ndt - ts[G$m]; G <- G[ok <- td > 1e-4, ]; td <- td[ok]
    # one vectorised call; the lower bound is the upper bound of the mirrored process
    s <- sg[G$i]; W <- ifelse(s > 0, ws[G$j], 1 - ws[G$j]); x0 <- (W - .5) * a; c <- 1 - g * td
    ld <- cogmod:::.ddm_lfpt0(td / c / a^2, 1 - W, W) - 2 * log(a) - 1.5 * log(c) + g * (a^2 / 4 * c - x0^2) / 2 + logdrift(a / 2 * c - x0, td, s * p[z$fr[G$i]], sv)
    den <- numeric(n); q <- tapply(qw[G$j] * qt[G$m] * exp(ld), G$i, sum); den[as.integer(names(q))] <- q
    ll <- sum(log((1 - po) * den + po * hn)); if (is.finite(ll)) -ll - dnorm(p[["po"]], -5, 1.5, log = TRUE) else 1e6 }
  fit <- function(...) { f <- lapply(list(...), function(s) nlminb(s, nll, control = list(iter.max = 60, rel.tol = 1e-7))); f[[which.min(sapply(f, `[[`, "objective"))]] }
  b <- c(setNames(rep(2, L), paste0("v", 1:L)), a = log(1.2), w = 0, ndt = log(.9 * quantile(z$rt, .02, names = FALSE)), po = -4.5)
  f0 <- fit(b); p0 <- f0$par; fg <- fit(c(p0, g = .05), c(p0, g = .4)); fz <- fit(c(p0, sz = 0)); lo <- p0; lo["ndt"] <- lo["ndt"] - .15; ft <- fit(c(lo, st = log(.12)))
  fr <- fit(c(ft$par, sz = -.5, sv = log(.4))); fa <- fit(c(fr$par, g = .2)); hi <- function(f) nll(f$par, 9, 17)   # refined quadrature for the comparison itself
  fr$objective <- hi(fr); fa$objective <- hi(fa); ft$objective <- hi(ft); fz$objective <- hi(fz)
  cat(sprintf("%s,%s,%.2f,%.2f,%.2f,%.2f,%.2f,%.3f,%.3f,%.4f\n", cells$condition[r], cells$id[r], f0$objective - fg$objective, f0$objective - fz$objective, f0$objective - ft$objective,
    f0$objective - fr$objective, fr$objective - fa$objective, fg$par[["g"]], fa$par[["g"]], plogis(p0[["po"]]))) }

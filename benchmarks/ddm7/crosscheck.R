# The Stan averages over sigmabias and sigmandt, and .ddm_ldens_var(), against a
# reference that shares neither's rule: a composite 48-node Gauss-Legendre rule
# over dyadic panels of PLAIN decision time, times a 96-node rule over the start
# point, on the 5-parameter density. 15,500 cells: typical values, ranges close
# to zero, edges, and fine scans across the rule switches. About ten minutes:
#
#   Rscript benchmarks/ddm7/crosscheck.R <scratch> stan &
#   for i in 0 1 2 3; do Rscript benchmarks/ddm7/crosscheck.R <scratch> ref $i 4 & done; wait
#   Rscript benchmarks/ddm7/crosscheck.R <scratch> report
a <- commandArgs(TRUE); S <- a[1]
suppressMessages(pkgload::load_all(".", quiet = TRUE))

cells <- function() {
  set.seed(20261231)
  lu <- function(n, lo, hi) exp(runif(n, log(lo), log(hi)))
  mk <- function(n, g, st0, sb, ...) {
    d <- data.frame(t = lu(n, 0.05, 3), v = rnorm(n, 0, 2), a = runif(n, 0.5, 2.5),
                    w = runif(n, 0.15, 0.85), sv = runif(n, 0, 2) * rbinom(n, 1, 0.6),
                    sb = sb, st0 = st0, k = rbinom(n, 1, 0.5))
    o <- list(...); for (nm in names(o)) d[[nm]] <- o[[nm]]
    d$g <- g; d
  }
  n <- 500
  G <- list(
    # typical values, each pattern of open ranges
    mk(n, "typ", lu(n, 1e-3, 0.5), 0), mk(n, "typ", 0, runif(n, 0.01, 0.95)),
    mk(n, "typ", lu(n, 1e-3, 0.5), runif(n, 0.01, 0.95)),
    # ranges close to zero, where a prior concentrated there would hold them
    mk(n, "tiny", lu(n, 1e-12, 1e-2), 0), mk(n, "tiny", 0, lu(n, 1e-12, 0.05)),
    mk(n, "tiny", lu(n, 1e-12, 1e-2), lu(n, 1e-12, 0.05)),
    # edges: start points next to a boundary, wide ranges, extreme times
    mk(n, "edge", lu(n, 1e-3, 2), runif(n, 0, 0.99) * rbinom(n, 1, 0.7),
       t = lu(n, 0.01, 10), v = rnorm(n, 0, 4), a = lu(n, 0.3, 4),
       w = plogis(rnorm(n, 0, 2.5)))
  )
  # fine scans, which cross every rule switch
  sc <- function(g, ...) { o <- list(...); n <- max(lengths(o))
    d <- data.frame(t = rep(0.4, n), v = 1.2, a = 1.3, w = 0.45, sv = 0.6, sb = 0, st0 = 0, k = 1)
    for (nm in names(o)) d[[nm]] <- o[[nm]]
    d$g <- g; d }
  st <- exp(seq(log(1e-4), log(1.5), length.out = 300))
  sbs <- seq(0.002, 0.985, length.out = 250)
  tt <- exp(seq(log(0.03), log(6), length.out = 300))
  for (k in 0:1) for (w in c(0.2, 0.45, 0.8)) {
    G <- c(G, list(sc("scan_st0", st0 = st, w = w, k = k), sc("scan_st0", st0 = st, sb = 0.4, w = w, k = k),
                   sc("scan_sb", sb = sbs, w = w, k = k), sc("scan_sb", sb = sbs, st0 = 0.12, w = w, k = k),
                   sc("scan_t", t = tt, st0 = 0.12, sb = 0.4, w = w, k = k),
                   sc("scan_t", t = tt, st0 = 0.12, w = w, k = k),
                   sc("scan_t", t = tt, sb = 0.4, w = w, k = k)))
  }
  cols <- c("t", "v", "a", "w", "sv", "sb", "st0", "k", "g")
  d <- do.call(rbind, lapply(G, function(x) x[cols]))
  d <- d[d$st0 > 0 | d$sb > 0, ]
  d$kind <- ifelse(d$sb == 0, "st0", ifelse(d$st0 == 0, "sw", "both"))
  rownames(d) <- NULL
  d
}
d <- cells()
NDT <- 0.18; POUT <- 0.03

if (a[2] == "stan") {
  code <- paste0("functions {\n", cogmod_ddm_stanvars()[[1]]$scode, "}
data { int N; vector[N] t; vector[N] v; vector[N] a; vector[N] w; vector[N] sv;
       vector[N] sb; vector[N] st0; array[N] int k; real ndt; real pout; }
generated quantities {
  vector[N] ld; vector[N] lm;
  for (n in 1:N) {
    ld[n] = cogmod_ddm_lpdf(t[n] | v[n], a[n], w[n], sv[n], sb[n], st0[n], 0, 0, k[n]);
    lm[n] = cogmod_ddm_lpdf(t[n] + ndt | v[n], a[n], w[n], sv[n], sb[n], st0[n], ndt, pout, k[n]);
  }
}")
  f <- file.path(S, "crosscheck.stan"); writeLines(code, f)
  m <- cmdstanr::cmdstan_model(f, dir = S, quiet = TRUE)
  fit <- m$sample(c(list(N = nrow(d), ndt = NDT, pout = POUT), as.list(d[1:8])),
                  fixed_param = TRUE, chains = 1, iter_sampling = 1, refresh = 0,
                  sig_figs = 17, show_messages = FALSE)
  saveRDS(list(ld = as.numeric(fit$draws("ld", format = "draws_matrix")),
               lm = as.numeric(fit$draws("lm", format = "draws_matrix"))),
          file.path(S, "crosscheck_stan.rds"))
  cat("stan done:", nrow(d), "cells\n")

} else if (a[2] == "ref") {
  i <- as.integer(a[3]); n <- as.integer(a[4])
  ix <- which((seq_len(nrow(d)) - 1) %% n == i)
  Gb <- cogmod:::.gauss_legendre(96); Gt <- cogmod:::.gauss_legendre(48)
  # the helper is the one thing shared with the package: it has to be the rule
  stopifnot(abs(sum(Gt$weights * Gt$nodes^40) - 2 / 41) < 1e-12)
  brute <- function(t, v, a, w, sv, sb, st0, k) {
    sw <- sb * min(2 * w, 2 * (1 - w))
    # every argument at full length: a scalar `k` would truncate the result
    dens <- function(u) {
      if (sw > 0) {
        b <- w + (sw / 2) * Gb$nodes
        U <- rep(u, each = 96); B <- rep(b, times = length(u)); m <- length(U)
        l <- cogmod:::.ddm_lfpt_resp(U, rep(v, m), rep(a, m), B, rep(k, m), rep(sv, m))
        colSums(matrix(exp(l), 96) * (Gb$weights / 2))
      } else {
        m <- length(u)
        exp(cogmod:::.ddm_lfpt_resp(u, rep(v, m), rep(a, m), rep(w, m), rep(k, m), rep(sv, m)))
      }
    }
    if (st0 == 0) return(log(dens(t)))
    lo <- max(t - st0, 0)
    e <- t * 2^(-(0:50)); e <- c(e[e > lo], lo)
    tot <- 0
    for (j in seq_len(length(e) - 1)) {
      half <- (e[j] - e[j + 1]) / 2
      if (half <= 0) next
      tot <- tot + half * sum(Gt$weights * dens((e[j] + e[j + 1]) / 2 + half * Gt$nodes))
    }
    # t - lo is the width integrated; it differs from st0 by rounding when st0 << t
    log(tot / (if (lo > 0) t - lo else st0))
  }
  x <- d[ix, ]
  r <- vapply(seq_len(nrow(x)), function(j) brute(x$t[j], x$v[j], x$a[j], x$w[j], x$sv[j],
                                                   x$sb[j], x$st0[j], x$k[j]), 0)
  saveRDS(list(ix = ix, r = r), file.path(S, sprintf("crosscheck_ref_%d.rds", i)))
  cat("ref", i, "done:", length(ix), "cells\n")

} else {
  d$ref <- NA
  for (f in list.files(S, "^crosscheck_ref_\\d+\\.rds$", full.names = TRUE)) {
    q <- readRDS(f); d$ref[q$ix] <- q$r
  }
  stopifnot(!anyNA(d$ref))
  st <- readRDS(file.path(S, "crosscheck_stan.rds")); d$stan <- st$ld; d$stan_mix <- st$lm
  d$r <- NA
  for (z in split(seq_len(nrow(d)), list(d$kind, seq_len(nrow(d)) %/% 500), drop = TRUE)) {
    d$r[z] <- with(d[z, ], cogmod:::.ddm_ldens_var(list(
      t = t, drift = v, boundary = a, bias = w, response = k,
      sigmadrift = sv, sigmabias = sb, sigmandt = st0)))
  }
  d$r_mix <- dcogmod_ddm(d$t + NDT, drift = d$v, boundary = d$a, bias = d$w, ndt = NDT,
                         response = d$k, sigmadrift = d$sv, sigmabias = d$sb,
                         sigmandt = d$st0, poutlier = POUT, log = TRUE)
  op <- options(width = 200)
  cat("cells:", nrow(d), " NaN or +Inf in Stan:", sum(is.nan(d$stan) | d$stan == Inf | is.nan(d$stan_mix)),
      " reference not finite:", sum(!is.finite(d$ref)), "\n\nlog density above -12:\n")
  err <- function(x, y, b) { q <- abs(x - y)[b]
    sprintf("max %.1e  99%% %.1e  over 1e-5 %3d", max(q), quantile(q, 0.99), sum(q > 1e-5)) }
  top <- is.finite(d$ref) & d$ref > -12
  for (g in unique(d$g)) for (k in c("st0", "sw", "both")) {
    b <- top & d$g == g & d$kind == k; if (!any(b)) next
    cat(sprintf("%-8s %-4s n %4d | Stan %s | R %s\n", g, k, sum(b), err(d$stan, d$ref, b), err(d$r, d$ref, b)))
  }
  d$err <- abs(d$stan - d$ref)
  d$near <- pmin(d$w, 1 - d$w)
  inside <- top & d$near >= 0.05 & d$st0 <= 0.5
  cat(sprintf("\nstart point 5%% or more from both boundaries and sigmandt <= 0.5 s: n %d, Stan max %.1e, over 1e-5: %d\n",
              sum(inside), max(d$err[inside]), sum(d$err[inside] > 1e-5)))
  cat(sprintf("outside that: n %d, Stan max %.1e, over 1e-5: %d\n",
              sum(top & !inside), max(d$err[top & !inside]), sum(d$err[top & !inside] > 1e-5)))
  cat("\nStan over 1e-5:\n")
  y <- d[top & d$err > 1e-5, ]
  print(y[order(-y$err), c("g", "kind", "t", "v", "a", "w", "sv", "sb", "st0", "k", "ref", "err")],
        digits = 3, row.names = FALSE)
  b <- is.finite(d$ref) & d$ref <= -12 & d$ref > -200
  cat(sprintf("\nbelow -12, down to -200: n %d, Stan max relative error %.1e (99%% %.1e)\n",
              sum(b), max(d$err[b] / abs(d$ref[b])), quantile(d$err[b] / abs(d$ref[b]), 0.99)))
  cat(sprintf("the mixture with ndt and poutlier, Stan against dcogmod_ddm(): %s\n",
              err(d$stan_mix, d$r_mix, top)))
  cat("\nlargest step of Stan's error between neighbouring scan points (a rule switch shows here):\n")
  for (g in c("scan_st0", "scan_sb", "scan_t")) {
    b <- top & d$g == g
    cat(sprintf("   %-9s %.1e\n", g, max(abs(diff((d$stan - d$ref)[b])))))
  }
  cat("\nsigmandt alone, close to zero: each side against the density at exactly 0\n")
  s <- d$g == "tiny" & d$kind == "st0"
  p0 <- with(d[s, ], cogmod:::.ddm_lfpt_resp(t, v, a, w, k, sv))
  rel <- d$st0[s] / d$t[s]
  for (cut in list(c(0, 1e-11), c(1e-11, 1e-9), c(1e-9, 1e-7), c(1e-7, 1e-5))) {
    b <- rel >= cut[1] & rel < cut[2] & p0 > -12
    if (any(b)) cat(sprintf("   sigmandt / t in [%g, %g): n %3d | Stan %.1e | R %.1e\n", cut[1], cut[2],
                            sum(b), max(abs(d$stan[s][b] - p0[b])), max(abs(d$r[s][b] - p0[b]))))
  }
  options(op)
}

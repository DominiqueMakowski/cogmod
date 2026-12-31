# What can an experiment tell about sigmabias, with sigmandt also real and free?
# For one design per call: simulate many trials at the truth, maximise the
# DDM-7's likelihood with sigmabias free and with it at 0, and scale the gap
# down to 1,000 trials. No priors, so this is what the data say. The package's
# Stan code through stanli, about a minute per design:
#
#   for i in 1 2 3 4 5 6; do Rscript benchmarks/ddm7/information.R $i & done; wait
#
# Prints, with bias free and with bias fixed at its true 0.5: the expected
# log-likelihood gain of sigmabias per 1,000 trials, the approximate standard
# error of logit(sigmabias) with 1,000 trials, and how far ndt and bias move
# when sigmabias is wrongly fixed at 0.
i <- as.integer(commandArgs(TRUE)[1]); n <- 20000L
D <- list(
  list("1 drift", v = 2),
  list("2 drifts", v = c(1.2, 2.4)),
  list("4 drifts", v = c(0.5, 1.5, 2.5, 3.5)),
  list("2 stimuli, 1 drift", v = c(-2, 2)),
  list("2 stimuli, 2 drifts", v = c(-2.4, -1.2, 1.2, 2.4)),
  list("4 drifts, 2 boundaries", v = c(0.5, 1.5, 2.5, 3.5), a = c(0.9, 1.5)),
  list("1 drift, 2 boundaries", v = 2, a = c(0.9, 1.5)),
  list("4 drifts, sigmabias 0.3", v = c(0.5, 1.5, 2.5, 3.5), sb = 0.3),
  list("4 drifts, sigmabias 0.9", v = c(0.5, 1.5, 2.5, 3.5), sb = 0.9),
  list("4 drifts, sigmandt 0.05", v = c(0.5, 1.5, 2.5, 3.5), st = 0.05),
  list("4 drifts, sigmandt 0.2", v = c(0.5, 1.5, 2.5, 3.5), st = 0.2),
  list("4 drifts, sigmandt 0", v = c(0.5, 1.5, 2.5, 3.5), st = 0),
  list("4 drifts, 2 bounds, sb 0.3", v = c(0.5, 1.5, 2.5, 3.5), a = c(0.9, 1.5), sb = 0.3),
  list("2 stimuli, 1 drift, sb 0.3", v = c(-2, 2), sb = 0.3),
  list("4 drifts, 2 bounds, sb 0.45", v = c(0.5, 1.5, 2.5, 3.5), a = c(0.9, 1.5), sb = 0.45))
if (is.na(i)) { cat(length(D), "designs\n"); quit() }
z <- utils::modifyList(list(a = 1.3, sb = 0.6, st = 0.12), D[[i]][-1])
suppressMessages(pkgload::load_all(".", quiet = TRUE)); suppressPackageStartupMessages(library(stanli))
L <- length(z$v); B <- length(z$a); set.seed(100 + i)
lev <- rep_len(seq_len(L), n); bl <- rep(seq_len(B), each = L, length.out = n)
r <- rcogmod_ddm(n, z$v[lev], z$a[bl], 0.5, 0.25, sigmadrift = 0.6, sigmabias = z$sb, sigmandt = z$st, poutlier = 0.02)
code <- paste0("functions {\n", cogmod_ddm_stanvars()[[1]]$scode, "}
data { int N; int L; int B; vector[N] Y; array[N] int dec; array[N] int lev; array[N] int bl; }
parameters { vector[L] mu; vector[B] a; real w; real sv; real sb; real st; real nd; real po; }
model { for (n in 1:N) target += cogmod_ddm_lpdf(Y[n] | mu[lev[n]], exp(a[bl[n]]), inv_logit(w), exp(sv),
                                  inv_logit(sb), exp(st), exp(nd), inv_logit(po), dec[n]); }")
m <- stanli_model(code = code, threads_per_chain = 1, data = list(N = n, L = L, B = B, Y = r$rt, dec = as.integer(r$response), lev = lev, bl = bl))
# with sigmandt 0, start and hold it at a value too small to matter
q0 <- c(z$v, log(z$a), 0, log(0.6), qlogis(z$sb), log(max(z$st, 1e-6)), log(0.25), qlogis(0.02))
nm <- c(rep("mu", L), rep("a", B), "w", "sv", "sb", "st", "nd", "po")
# one evaluation serves the value and the gradient at a point
memo <- new.env(); memo$q <- NA
G <- function(q) { if (!identical(q, memo$q)) { memo$g <- log_prob_grad(m, q); memo$q <- q }; memo$g }
fit <- function(hold, q) {
  hold <- c(hold, if (z$st == 0) "st"); fr <- !nm %in% hold; full <- function(x) { q[fr] <- x; q }
  # off the truth, where nlminb() can stop at once
  o <- nlminb(q[fr] + 0.03, function(x) { v <- -G(full(x))$lp; if (is.finite(v)) v else 1e9 },
    function(x) -G(full(x))$grad[fr], control = list(iter.max = 40, rel.tol = 1e-8)); list(q = full(o$par), ll = -o$objective, fr = fr) }
se <- function(f) { k <- which(f$fr); e <- 1e-4
  H <- sapply(k, function(j) { d <- replace(numeric(length(nm)), j, e); (log_prob_grad(m, f$q + d)$grad[k] - log_prob_grad(m, f$q - d)$grad[k]) / (2 * e) })
  sqrt(diag(solve(-(H + t(H)) / 2)) * n / 1000)[match("sb", nm[k])] }
none <- replace(q0, nm == "sb", -9)
for (b in c("free", "fixed")) { h <- if (b == "fixed") "w"
  f1 <- fit(h, q0); f0 <- fit(c(h, "sb"), none); g <- function(f, k) f$q[nm == k]
  cat(sprintf("RESULT %-28s bias %-5s gain per 1000 trials %5.2f; SE logit(sigmabias) %4.2f; estimate %.2f; fixing it at 0 moves ndt %+4.0f ms, bias %+.3f, sigmandt %+4.0f ms\n",
    D[[i]][[1]], b, (f1$ll - f0$ll) * 1000 / n, tryCatch(se(f1), error = function(e) NA, warning = function(w) NA), plogis(g(f1, "sb")),
    1000 * (exp(g(f0, "nd")) - 0.25), plogis(g(f0, "w")) - 0.5, 1000 * (exp(g(f0, "st")) - z$st))) }

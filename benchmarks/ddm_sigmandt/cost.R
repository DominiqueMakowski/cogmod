# Cost per gradient and error of that average in Stan, next to the 7-parameter
# wiener_lpdf() the package uses today. 200 simulated trials, one parameter
# point, no brms program around it. About 2.5 minutes, mostly compilation.
#
#   Rscript benchmarks/ddm_sigmandt/cost.R
suppressMessages(pkgload::load_all(".", quiet = TRUE)); ns <- asNamespace("cogmod")
extra <- "
// average of cogmod_wfpt_lpdf() over a uniform non-decision range st0 and start range sw, fixed nodes
real st0_lpdf(real t, real a, real w, real v, real sv, real st0, data vector x, data vector lq) {
  real wl = 1 - w; real cc = square(a * wl) / 2; real cut = cc / (fmax(1.5, cc / t) + 16);
  real lt = log(t); real half = (t - st0 > cut ? -log1p(-st0 / t) : lt - log(cut)) / 2; int M = num_elements(x); vector[M] lp;
  for (m in 1:M) { real s = lt + half * (x[m] - 1); lp[m] = lq[m] + s + cogmod_wfpt_lpdf(exp(s) | a, w, v, sv); }
  return log_sum_exp(lp) + log(half) - log(st0);
}
real sw_lpdf(real t, real a, real w, real v, real sv, real sw, data vector z, data vector lz) {
  int K = num_elements(z); vector[K] lp;
  for (k in 1:K) lp[k] = lz[k] - log2() + cogmod_wfpt_lpdf(t | a, w + sw / 2 * z[k], v, sv);
  return log_sum_exp(lp);
}
real both_lpdf(real t, real a, real w, real v, real sv, real sw, real st0, data vector z, data vector lz, data vector x, data vector lq) {
  int K = num_elements(z); vector[K] lp;
  for (k in 1:K) lp[k] = lz[k] - log2() + st0_lpdf(t | a, w + sw / 2 * z[k], v, sv, st0, x, lq);
  return log_sum_exp(lp);
}
"
code <- paste0("functions {
", ns$.WFPT_STAN, extra, "}
data { int N; vector[N] y; array[N] int k; int mode; int M; vector[M] x; vector[M] lq; int K; vector[K] z; vector[K] lz; }
parameters { real v; real<lower=0> a; real<lower=0, upper=1> w; real<lower=0> ndt; real<lower=0> sv; real<lower=0, upper=1> sb; real<lower=0> st0; }
model { v ~ normal(0, 5); a ~ normal(1, 2); ndt ~ normal(0.3, 0.2); sv ~ normal(0, 1); st0 ~ normal(0, 0.2);
  for (n in 1:N) { real wk = k[n] ? w : 1 - w; int s = k[n] ? 1 : -1; real t = y[n] - ndt; real sw = sb * 2 * fmin(wk, 1 - wk);
    if (t <= 0) target += negative_infinity();
    else if (mode == 0) target += cogmod_wfpt_lpdf(t | a, wk, s * v, 0);
    else if (mode == 1) target += cogmod_wfpt_lpdf(t | a, wk, s * v, sv);
    else if (mode == 2) target += wiener_lpdf(t + 1e-10 | a, 1e-10, wk, s * v, sv, 0, st0, 1e-3);
    else if (mode == 3) target += st0_lpdf(t | a, wk, s * v, sv, st0, x, lq);
    else if (mode == 4) target += wiener_lpdf(t + 1e-10 | a, 1e-10, wk, s * v, sv, sw, 0, 1e-3);
    else if (mode == 5) target += sw_lpdf(t | a, wk, s * v, sv, sw, z, lz);
    else if (mode == 6) target += wiener_lpdf(t + 1e-10 | a, 1e-10, wk, s * v, sv, sw, st0, 1e-3);
    else target += both_lpdf(t | a, wk, s * v, sv, sw, st0, z, lz, x, lq); } }")
dir <- tempfile("st0"); dir.create(dir); stan <- file.path(dir, "st0.stan"); writeLines(code, stan)
mod <- cmdstanr::cmdstan_model(stan, compile_model_methods = TRUE, dir = dir, quiet = TRUE)
set.seed(1); d <- rcogmod_ddm(200, 2, 1.3, .5, .25, sigmadrift = .6, sigmabias = .3, sigmandt = .12)
mk <- function(mode, M, K) { q <- ns$.gauss_legendre(M); r <- ns$.gauss_legendre(K); list(N = 200, y = d$rt, k = d$response, mode = mode, M = M, x = q$nodes, lq = log(q$weights), K = K, z = r$nodes, lz = log(r$weights)) }
cfg <- list(`DDM-4` = c(0, 2, 2), `DDM-5` = c(1, 2, 2), `sigmandt: today` = c(2, 2, 2), `sigmandt: 7 nodes` = c(3, 7, 2), `sigmandt: 9 nodes` = c(3, 9, 2), `sigmandt: 11 nodes` = c(3, 11, 2), `sigmandt: 15 nodes` = c(3, 15, 2),
  `sigmabias: today` = c(4, 2, 2), `sigmabias: 7 nodes` = c(5, 2, 7), `both: today` = c(6, 2, 2), `both: 7 x 9 nodes` = c(7, 9, 7), `both: 7 x 11 nodes` = c(7, 11, 7), `both: 25 x 40 (ref)` = c(7, 40, 25), `sigmandt: 60 (ref)` = c(3, 60, 2), `sigmabias: 40 (ref)` = c(5, 2, 40))
init <- list(v = 2, a = 1.3, w = .5, ndt = min(d$rt) - .03, sv = .6, sb = .3, st0 = .12)
fits <- lapply(cfg, function(z) { f <- suppressWarnings(suppressMessages(mod$sample(mk(z[1], z[2], z[3]), chains = 1, fixed_param = TRUE, iter_sampling = 1, init = list(init), refresh = 0, show_messages = FALSE, show_exceptions = FALSE))); f$init_model_methods(verbose = FALSE); f })
u <- fits[[1]]$unconstrain_variables(init); G <- lapply(fits, function(f) f$grad_log_prob(u)); lp <- sapply(G, attr, "log_prob"); ref <- c(NA, NA, rep(14, 5), 15, 15, rep(13, 3), NA, NA, NA)
B <- c(400, 400, 1, 80, 60, 50, 40, 1, 80, 1, 12, 10); tm <- matrix(NA, 5, 12, dimnames = list(NULL, names(cfg)[1:12]))
cat("fits ready\n"); for (r in 1:5) for (j in sample(12)) tm[r, j] <- 1000 * system.time(for (i in seq_len(B[j])) fits[[j]]$grad_log_prob(u))[["elapsed"]] / B[j]
m <- apply(tm, 2, median)
print(data.frame(ms = round(m, 2), x_DDM5 = round(m / m[2], 1), lp_error = sapply(1:12, function(i) if (is.na(ref[i])) NA else signif(lp[i] - lp[ref[i]], 2)),
  worst_rel_grad_error = sapply(1:12, function(i) if (is.na(ref[i])) NA else signif(max(abs(G[[i]] - G[[ref[i]]]) / pmax(1, abs(G[[ref[i]]]))), 2))))

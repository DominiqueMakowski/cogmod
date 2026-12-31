# Cost per gradient of the collapse in Stan, against the DDM-4 and DDM-5, and of
# one mid-trial change of drift by quadrature. 1000 simulated trials. About 3
# minutes, mostly compilation.
#
#   Rscript benchmarks/ddm_collapse/cost.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
extra <- "
// linear collapse: half-width (a / 2)(1 - g t); exact
real lc_lpdf(real t, real a, real w, real v, real sv, real g) {
  real c = 1 - g * t;
  if (c <= 0) return negative_infinity();
  real b = a / 2; real x0 = (w - 0.5) * a; real D = b * c - x0;
  real lf = cogmod_wfpt0(t / (c * square(a)), 1 - w, w) - 2 * log(a) - 1.5 * log(c) + 0.5 * g * (square(b) * c - square(x0));
  if (sv == 0) return lf + v * D - 0.5 * square(v) * t;
  real s2 = square(sv);
  return lf + (s2 * square(D) + 2 * v * D - square(v) * t) / (2 * (1 + s2 * t)) - 0.5 * log1p(s2 * t);
}
real trans(real X, real X0, real s, real a) {
  real u = s / square(a);
  if (u < 0.2) { real r = 0; real h = 1 / (2 * s);
    for (k in -2:2) r += exp(-square(X - X0 + 2 * k * a) * h) - exp(-square(X + X0 + 2 * k * a) * h);
    return r / sqrt(2 * pi() * s); }
  real r = 0; real p = pi() / a;
  for (n in 1:6) r += sin(n * p * X) * sin(n * p * X0) * exp(-square(n * p) * s / 2);
  return 2 * r / a;
}
// drift v1 until t1, then v2; constant bounds; N Gauss-Legendre nodes
real two_lpdf(real t, real a, real w, real v1, real v2, real t1, data vector x, data vector q) {
  if (t <= t1) return cogmod_wfpt_lpdf(t | a, w, v1, 0);
  real tau = t - t1; real top = fmin(a, fmax(0, v2) * tau + 7 * sqrt(tau)); real X0 = w * a; real s = 0; real la = 2 * log(a);
  for (i in 1:num_elements(x)) { real y = top * (x[i] + 1) / 2; real wl = y / a;
    s += q[i] * trans(a - y, X0, t1, a) * exp(cogmod_wfpt0(tau / square(a), wl, 1 - wl) - la + v1 * (a - y - X0) - 0.5 * square(v1) * t1 + v2 * y - 0.5 * square(v2) * tau); }
  return log(s * top / 2);
}
"
code <- paste0("functions {\n", cogmod:::.WFPT_STAN, extra, "}
data { int N; vector[N] y; array[N] int k; int mode; int M; vector[M] x; vector[M] q; real t1; }
parameters { real v; real v2; real<lower=0> a; real<lower=0, upper=1> w; real<lower=0> ndt; real g; real<lower=0> sv; }
model { v ~ normal(0, 5); v2 ~ normal(0, 5); a ~ normal(1, 2); ndt ~ normal(0.3, 0.2); g ~ normal(0, 1); sv ~ normal(0, 1);
  for (n in 1:N) { real wk = k[n] ? w : 1 - w; int s = k[n] ? 1 : -1; real t = y[n] - ndt;
    if (t <= 0) target += negative_infinity();
    else if (mode == 0) target += cogmod_wfpt_lpdf(t | a, wk, s * v, 0);
    else if (mode == 1) target += lc_lpdf(t | a, wk, s * v, 0, g);
    else if (mode == 2) target += cogmod_wfpt_lpdf(t | a, wk, s * v, sv);
    else if (mode == 3) target += lc_lpdf(t | a, wk, s * v, sv, g);
    else target += two_lpdf(t | a, wk, s * v, s * v2, t1, x, q); } }")
dir <- tempfile("tv"); dir.create(dir); stan <- file.path(dir, "tv.stan"); writeLines(code, stan)
mod <- cmdstanr::cmdstan_model(stan, compile_model_methods = TRUE, dir = dir, quiet = TRUE)
set.seed(1); d <- rcogmod_ddm(1000, 2, 1.4, .5, .3); d$rt <- pmin(d$rt, 1.9)
mk <- function(mode, N) { q <- cogmod:::.gauss_legendre(N); list(N = 1000, y = d$rt, k = d$response, mode = mode, M = N, x = q$nodes, q = q$weights, t1 = .1) }
cfg <- list(`DDM-4` = c(0, 4), `DDM-4 + linear collapse` = c(1, 4), `DDM-5` = c(2, 4), `DDM-5 + linear collapse` = c(3, 4), `drift switch, 8 nodes` = c(4, 8), `drift switch, 12 nodes` = c(4, 12), `drift switch, 16 nodes` = c(4, 16))
init <- list(v = 2, v2 = 2.4, a = 1.4, w = .52, ndt = .22, g = .2, sv = .6)
fits <- lapply(cfg, function(z) { f <- suppressWarnings(suppressMessages(mod$sample(mk(z[1], z[2]), chains = 1, fixed_param = TRUE, iter_sampling = 1, init = list(init), refresh = 0, show_messages = FALSE, show_exceptions = FALSE)))
  f$init_model_methods(verbose = FALSE); f })
u <- fits[[1]]$unconstrain_variables(init)
cat("R agrees with Stan:\n"); source("benchmarks/ddm_collapse/density.R"); td <- d$rt - .22
pri <- fits[[1]]$log_prob(u, jacobian = FALSE) - sum(ifelse(d$response == 1, lc_ld(td, 2, 1.4, .52, 0, 1), lc_ld(td, 2, 1.4, .52, 0, 0)))
R <- c(sum(ifelse(d$response == 1, lc_ld(td, 2, 1.4, .52, .2, 1), lc_ld(td, 2, 1.4, .52, .2, 0))), sum(ifelse(d$response == 1, lc_ld(td, 2, 1.4, .52, .2, 1, .6), lc_ld(td, 2, 1.4, .52, .2, 0, .6))),
       sum(ifelse(d$response == 1, two_ld(td, c(2, 2.4), 1.4, .52, c(0, 0), .1, 1, 16), two_ld(td, c(2, 2.4), 1.4, .52, c(0, 0), .1, 0, 16))))
print(signif(c(collapse4 = fits[[2]]$log_prob(u, jacobian = FALSE) - pri - R[1], collapse5 = fits[[4]]$log_prob(u, jacobian = FALSE) - pri - R[2], switch16 = fits[[7]]$log_prob(u, jacobian = FALSE) - pri - R[3]), 2))
cat("worst relative gradient error against central differences\n")
print(sapply(fits, function(f) { G <- as.numeric(f$grad_log_prob(u)); H <- sapply(seq_along(u), function(j) { e <- replace(0 * u, j, 1e-5); (f$log_prob(u + e) - f$log_prob(u - e)) / 2e-5 }); signif(max(abs(G - H) / pmax(1, abs(H))), 2) }))
B <- c(400, 400, 400, 400, 30, 20, 15); tm <- matrix(NA, 9, length(fits), dimnames = list(NULL, names(cfg)))
for (r in 1:9) for (j in sample(length(fits))) tm[r, j] <- 1000 * system.time(for (i in seq_len(B[j])) fits[[j]]$grad_log_prob(u))[["elapsed"]] / B[j]
m <- apply(tm, 2, median); print(round(cbind(ms_per_gradient = m, ratio_to_DDM4 = m / m[1]), 2))

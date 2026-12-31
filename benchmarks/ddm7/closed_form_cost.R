# Cost per gradient and agreement of the hybrid start-point average, next to the
# fixed rules of fixed_rules.R. No brms program around it. CmdStan, 3 minutes:
#   Rscript benchmarks/ddm7/closed_form_cost.R <scratch directory>
suppressMessages(pkgload::load_all(".", quiet = TRUE))
ns <- asNamespace("cogmod"); source("benchmarks/ddm7/fixed_rules.R")
q7 <- ns$.ddm_range_quad(7L); qb <- ns$.ddm_range_quad(15L); us <- "0.203"
hyb <- paste0("
// one image term of the exact small-time average; c = 2 k a
real hy_term(real c, real t, real v, real s22, real d, real V, real rV, real z1, real z2, real lead) {
  real m = v * t - c * d;
  real G = c * (0.5 * s22 * c - v) - lead;
  real b1 = (z1 - m) / rV;
  real b2 = (z2 - m) / rV;
  real D = b1 > 0 ? exp(G + cogmod_log_Phi(-b1)) - exp(G + cogmod_log_Phi(-b2))
                  : exp(G + cogmod_log_Phi(b2)) - exp(G + cogmod_log_Phi(b1));
  return V * (exp(G - 0.5 * square(b1)) - exp(G - 0.5 * square(b2)))
         + t * (v - c * s22) * rV * 2.5066282746310002 * D;
}
real hy_avg(real t, real a, real a2, real z1, real z2, real v, real s22,
            vector z, vector s1, vector s2, vector s3, vector s4) {
  if (t > 1e140 * a2 || t < 1e-140 * a2) return negative_infinity();
  real u = t / a2;
  real d = 1 + s22 * t;
  if (u < ", us, ") {
    real V = t * d;
    real rV = sqrt(V);
    real x1 = (z1 - v * t) / rV;
    real x2 = (z2 - v * t) / rV;
    real lead = x1 > 0 ? -0.5 * square(x1) : (x2 < 0 ? -0.5 * square(x2) : 0);
    real S = hy_term(0, t, v, s22, d, V, rV, z1, z2, lead)
             + hy_term(-2 * a, t, v, s22, d, V, rV, z1, z2, lead)
             + hy_term(2 * a, t, v, s22, d, V, rV, z1, z2, lead);
    if (!(S > 0)) return negative_infinity();
    return log(S) + lead - log(z2 - z1) - 0.91893853320467274 - 1.5 * log(t) - 0.5 * log(d) + 2 * log(a);
  }
  real l = square(pi()) * u / 2;
  vector[7] S = s1 + exp(-3 * l) * s2 + exp(-8 * l) * s3 + exp(-15 * l) * s4;
  if (!(min(S) > 0)) return negative_infinity();
  return log_sum_exp(log((0.5 * ", q7$w, ") .* S) + (s22 / (2 * d)) * square(z) + (v / d) * z)
         - square(v) * t / (2 * d) - 0.5 * log(d) + log(pi()) - l;
}
real hy_lpdf(real t, real a, real w, real v, real sv, real sw, real st0) {
  real a2 = square(a);
  real wl = 1 - w;
  real z1 = a * (wl - 0.5 * sw);
  real z2 = a * (wl + 0.5 * sw);
  if (z1 <= 0) return negative_infinity();
  real s22 = square(sv);
  vector[7] z = rep_vector(0, 7);
  vector[7] s1 = z; vector[7] s2 = z; vector[7] s3 = z; vector[7] s4 = z;
  if (t >= ", us, " * a2) {
    vector[7] y = wl + (0.5 * sw) * ", q7$x, ";
    vector[7] c1 = cos(pi() * y);
    z = a * y;
    s1 = sin(pi() * y);
    s2 = 4 * (s1 .* c1);
    s3 = 3 * (s1 .* (3 - 4 * square(s1)));
    s4 = 16 * (s1 .* c1 .* (1 - 2 * square(s1)));
  }
  if (st0 < 1e-8 * t) return hy_avg(t - st0 / 2, a, a2, z1, z2, v, s22, z, s1, s2, s3, s4) - 2 * log(a);
  real h = cogmod_ddm_st0_half(t, z1, st0);
  array[15] real lp = {
", paste(sprintf("    %s + h * %s + hy_avg(t * exp(h * %s), a, a2, z1, z2, v, s22, z, s1, s2, s3, s4)", qb$lw, qb$x1, qb$x1), collapse = ",\n"), "
  };
  if (max(lp) == negative_infinity()) return negative_infinity();
  return log_sum_exp(lp) + log(h * t / st0) - 2 * log(a);
}
")
code <- paste0("functions {\n", ns$.LOG_PHI_STAN_PRELUDE, fixed_swap(ns$.DDM_STAN_PRELUDE), hyb, "}
data { int N; vector[N] y; array[N] int k; int mode; }
parameters { real v; real<lower=0> a; real<lower=0, upper=1> w; real<lower=0> ndt; real<lower=0> sv; real<lower=0, upper=1> sb; real<lower=0> st0; }
model { v ~ normal(0, 5); a ~ normal(1, 2); ndt ~ normal(0.3, 0.2); sv ~ normal(0, 1); st0 ~ normal(0, 0.2);
  for (n in 1:N) { real wk = k[n] ? w : 1 - w; int s = k[n] ? 1 : -1; real t = y[n] - ndt; real sw = sb * 2 * fmin(wk, 1 - wk);
    if (t <= 0) target += negative_infinity();
    else if (mode == 0) target += cogmod_wfpt_lpdf(t | a, wk, s * v, sv);
    else if (mode == 1) target += cogmod_ddm_st0_lpdf(t | a, wk, s * v, sv, st0);
    else if (mode == 2) target += cogmod_ddm_sw_lpdf(t | a, wk, s * v, sv, sw, 0);
    else if (mode == 3) target += hy_lpdf(t | a, wk, s * v, sv, sw, 0);
    else if (mode == 4) target += cogmod_ddm_sw_lpdf(t | a, wk, s * v, sv, sw, st0);
    else target += hy_lpdf(t | a, wk, s * v, sv, sw, st0); } }")
dir <- file.path(commandArgs(TRUE)[1], "hyb"); dir.create(dir, FALSE); stan <- file.path(dir, "hyb.stan"); writeLines(code, stan)
t0 <- Sys.time()
mod <- cmdstanr::cmdstan_model(stan, compile_model_methods = TRUE, dir = dir, quiet = TRUE)
N <- 1000; set.seed(1)
d <- rcogmod_ddm(N, 2, 1.3, .5, .25, sigmadrift = .6, sigmabias = .3, sigmandt = .12)
b <- min(d$rt) - .03
pts <- list(truth = list(v = 2, a = 1.3, w = .5, ndt = b, sv = .6, sb = .3, st0 = .12),
            wide_sb = list(v = 1.5, a = 1.1, w = .55, ndt = b * .9, sv = .9, sb = .8, st0 = .2),
            narrow = list(v = 2.5, a = 1.8, w = .45, ndt = b * .95, sv = .3, sb = .08, st0 = .05))
nm <- c("DDM-5", "st0 now", "sw now", "sw hybrid", "both now", "both hybrid"); B <- c(60, 10, 12, 30, 2, 6)
fits <- lapply(0:5, function(m) { f <- suppressWarnings(suppressMessages(mod$sample(list(N = N, y = d$rt, k = d$response, mode = m),
  chains = 1, fixed_param = TRUE, iter_sampling = 1, init = pts[1], refresh = 0, show_messages = FALSE, show_exceptions = FALSE))); f$init_model_methods(verbose = FALSE); f })
cat("ready after", format(Sys.time() - t0), "\n")
for (p in names(pts)) {
  u <- fits[[1]]$unconstrain_variables(pts[[p]])
  G <- lapply(fits, function(f) f$grad_log_prob(u)); lp <- sapply(G, attr, "log_prob")
  gd <- function(i, j) max(abs(G[[i]] - G[[j]]) / pmax(1, abs(G[[j]])))
  tm <- matrix(NA, 11, 6)
  for (r in 1:11) for (j in sample(6)) tm[r, j] <- 1e3 * system.time(for (i in seq_len(B[j])) fits[[j]]$grad_log_prob(u))[["elapsed"]] / B[j]
  x <- tm / tm[, 1]; m <- apply(x, 2, median)
  cat("\n==", p, " share of trials with u <", us, ":", round(mean((d$rt - pts[[p]]$ndt) / pts[[p]]$a^2 < as.numeric(us)), 2), "\n")
  print(data.frame(program = nm, ms = round(apply(tm, 2, median), 2), x_DDM5 = round(m, 1), lo = round(apply(x, 2, min), 1), hi = round(apply(x, 2, max), 1)), row.names = FALSE)
  cat(sprintf("sw:   total lp hybrid - now %.1e, worst rel. gradient gap %.1e\nboth: total lp hybrid - now %.1e, worst rel. gradient gap %.1e\n",
              lp[4] - lp[3], gd(4, 3), lp[6] - lp[5], gd(6, 5)))
}
cat("total", format(Sys.time() - t0), "\n")

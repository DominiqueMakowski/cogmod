# WALNUTS against NUTS on small targets, both through stanli (README, "WALNUTS")
#
# The multilevel fits say that WALNUTS mixes badly, not why. These targets
# have no cogmod code in them and separate the candidates:
#
#   iid     40 independent normals: nothing to go wrong
#   corr    20 normals in a chain correlated at 0.95: correlation, no curvature
#   ncp     a non-centred hierarchy, as brms writes participants' deviations
#   funnel  Neal's funnel: curvature, what WALNUTS is made for. P(y < -4) is
#           0.091, so it also shows which sampler reaches the neck
#
# Needs stanli >= 0.47.0. About a minute. From the package root:
#
#   Rscript benchmarks/nutpieR/walnuts_controls.R

suppressPackageStartupMessages(library(stanli))
seeds <- 1:8

set.seed(1)
g <- rep(1:10, each = 100)
d <- list(N = 1000, J = 10, g = g, y = 1 + 0.3 * rnorm(10)[g] + 0.6 * rnorm(1000))
targets <- list(
  iid = stanli_model(code = "parameters { vector[40] x; } model { x ~ std_normal(); }"),
  corr = stanli_model(code = "parameters { vector[20] x; }
    model { x[1] ~ std_normal();
            for (i in 2:20) x[i] ~ normal(0.95 * x[i - 1], sqrt(1 - 0.95^2)); }"),
  ncp = stanli_model(data = d, code = "
    data { int N; int J; array[N] int g; vector[N] y; }
    parameters { real b; real<lower=0> tau; real<lower=0> s; vector[J] z; }
    model { b ~ normal(0, 2); tau ~ normal(0, 1); s ~ normal(0, 1); z ~ std_normal();
            y ~ normal(b + tau * z[g], s); }"),
  funnel = stanli_model(code = "parameters { real y; vector[9] x; }
    model { y ~ normal(0, 3); x ~ normal(0, exp(y / 2)); }"))
# Warmup and sampling draws per chain: the funnel's tail needs more.
iter <- list(iid = c(500, 500), corr = c(500, 500), ncp = c(500, 500), funnel = c(1000, 5000))
arms <- list(
  "NUTS" = function(m, s, n) sample_model(m, seed = s, warmup = n[1], samples = n[2], refresh = 0),
  "NUTS, delta 0.99" = function(m, s, n) sample_model(m, seed = s, warmup = n[1], samples = n[2],
                                                      refresh = 0, delta = 0.99),
  "WALNUTS" = function(m, s, n) sample_walnuts(m, seed = s, warmup = n[1], samples = n[2], refresh = 0),
  # Larger than the default of 0.5: fewer steps are halved, so fewer
  # trajectories are cut short (README, "WALNUTS").
  "WALNUTS, max_error 2" = function(m, s, n) sample_walnuts(m, seed = s, warmup = n[1], samples = n[2],
                                                            refresh = 0, max_error = 2))

mmm <- function(x, digits) {
  f <- function(v) formatC(v, format = "f", digits = digits)
  paste0(f(stats::median(x)), " [", f(min(x)), ", ", f(max(x)), "]")
}
out <- do.call(rbind, lapply(names(targets), function(t) do.call(rbind, lapply(names(arms), function(a) {
  r <- vapply(seeds, function(s) {
    dr <- posterior::as_draws_array(arms[[a]](targets[[t]], s, iter[[t]]))
    e <- posterior::summarise_draws(dr, "ess_bulk", "rhat")
    e <- e[e$variable != "lp__", ]
    c(min(e$ess_bulk), max(e$rhat), if (t == "funnel") mean(dr[, , "y"] < -4) else NA)
  }, numeric(3))
  data.frame(target = t, sampler = a, min_bulk_ess = mmm(r[1, ], 0), rhat_max = round(max(r[2, ]), 3),
             neck = if (t == "funnel") mmm(r[3, ], 3) else "")
}))))
cat("stanli", as.character(utils::packageVersion("stanli")), "- median [min, max] over", length(seeds),
    "seeds, 4 chains; neck = P(y < -4), truth", round(stats::pnorm(-4 / 3), 3), "\n")
print(out, row.names = FALSE, right = FALSE)

# Fixing a range through a constant(0) prior instead of in bf(): does it work
# end to end, and does it cost the same? 600 simulated trials with sigmadrift
# alone, fitted twice by CmdStan: sigmabias and sigmandt fixed in bf() (A), and
# left out of bf() with constant(0) priors (B). About five minutes, mostly the
# two compilations:
#
#   Rscript benchmarks/ddm7/constant_prior.R
suppressMessages({ pkgload::load_all(".", quiet = TRUE); library(brms) })
set.seed(3)
d <- rcogmod_ddm(600, drift = 1.5, boundary = 1.3, bias = 0.5, ndt = 0.25,
                 sigmadrift = 0.6, poutlier = 0.02)
names(d) <- c("RT", "Error")
fA <- bf(RT | dec(Error) ~ 1, boundary ~ 1, bias ~ 1, ndt ~ 1, poutlier ~ 1,
         sigmabias = 0, sigmandt = 0, family = cogmod_ddm())
fB <- bf(RT | dec(Error) ~ 1, boundary ~ 1, bias ~ 1, ndt ~ 1, poutlier ~ 1,
         family = cogmod_ddm())
pA <- cogmod_priors(fA, d)
pB <- cogmod_priors(fB, d)
pB$prior[pB$class %in% c("sigmabias", "sigmandt")] <- "constant(0)"
fit <- function(f, p) {
  brm(f, data = d, prior = p, init = cogmod_inits(f, d), stanvars = cogmod_stanvars(f),
      chains = 2, cores = 2, iter = 500, warmup = 250, seed = 11, backend = "cmdstanr",
      refresh = 0, silent = 2)
}
A <- fit(fA, pA)
B <- fit(fB, pB)
cat("B declares them in:\n",
    grep("sigma(bias|ndt)( = 0)?;", strsplit(stancode(B), "\n")[[1]], value = TRUE), sep = "\n")
el <- function(m) colSums(rstan::get_elapsed_time(m$fit))[["sample"]]
lf <- function(m) { np <- nuts_params(m); sum(np$Value[np$Parameter == "n_leapfrog__"]) }
cat(sprintf("\nseconds per 1,000 leapfrog steps after warmup: A %.2f, B %.2f\n",
            1e3 * el(A) / lf(A), 1e3 * el(B) / lf(B)))
cat("\nA\n"); print(round(posterior_summary(A)[1:6, ], 3))
cat("\nB\n"); print(round(posterior_summary(B)[1:8, ], 3))
ll <- log_lik(B)
cat("\nB: log_lik()", dim(ll), "all finite:", all(is.finite(ll)),
    "| posterior_predict()", dim(posterior_predict(B, ndraws = 5)), "\n")
print(loo(B)$estimates)
print(summary(B))

# Does the DDM-7 sample? One brm() fit per call, as a user would run it, on
# trials simulated with both sigmabias and sigmandt real. A first look, not a
# recovery study: that needs the cluster.
#
#   Rscript benchmarks/ddm7/fit.R <scratch> <backend> <model> <seed> [trials] [warmup] [sampling]
#
# <backend>: cmdstanr, or stanli with a brms that has it. <model>: ddm5, ddm6_sw, ddm6_st0 or ddm7.
a <- commandArgs(TRUE)
S <- a[1]; backend <- a[2]; model <- a[3]; seed <- as.integer(a[4])
num <- function(i, default) if (length(a) >= i) as.integer(a[i]) else default
N <- num(5, 1000L); warm <- num(6, 500L); samp <- num(7, 500L)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
suppressPackageStartupMessages(library(brms))

true <- c(mu = 2, boundary = 1.3, bias = 0.5, sigmadrift = 0.6, sigmabias = 0.6,
          sigmandt = 0.12, ndt = 0.25, poutlier = 0.02)
set.seed(seed)
r <- rcogmod_ddm(N, true[["mu"]], true[["boundary"]], true[["bias"]], true[["ndt"]],
                 sigmadrift = true[["sigmadrift"]], sigmabias = true[["sigmabias"]],
                 sigmandt = true[["sigmandt"]], poutlier = true[["poutlier"]])
d <- data.frame(RT = r$rt, Error = r$response)

sw <- model %in% c("ddm6_sw", "ddm7")
st0 <- model %in% c("ddm6_st0", "ddm7")
f <- do.call(bf, c(
  list(RT | dec(Error) ~ 1, boundary ~ 1, bias ~ 1, sigmadrift ~ 1, ndt ~ 1, poutlier ~ 1),
  if (sw) list(sigmabias ~ 1) else list(sigmabias = 0),
  if (st0) list(sigmandt ~ 1) else list(sigmandt = 0), list(family = cogmod_ddm())))
set.seed(seed)
initf <- cogmod_inits(f, d); invisible(initf(1)); init <- lapply(1:4, initf)
set.seed(NULL)  # processx < 3.9 tags chains from R's RNG
t0 <- Sys.time()
fit <- brm(f, data = d, prior = cogmod_priors(f, d), init = init, stanvars = cogmod_stanvars(f),
           chains = 4, cores = 4, warmup = warm, iter = warm + samp, seed = seed,
           backend = backend, refresh = 0, silent = 2)
wall <- as.numeric(Sys.time() - t0, units = "secs")
saveRDS(fit, file.path(S, sprintf("fit_%s_%s_%d.rds", backend, model, seed)))

np <- nuts_params(fit)
x <- posterior::as_draws_df(fit)
link <- list(mu = identity, boundary = function(q) log1p(exp(q)), bias = plogis,
             sigmadrift = function(q) log1p(exp(q)), sigmabias = plogis, sigmandt = exp,
             ndt = exp, poutlier = plogis)
cat(sprintf("RESULT %s %s seed %d, %d trials: %.0f s with compilation, %.1f leapfrog steps per draw, %d divergent, %d at max treedepth\n",
            backend, model, seed, N, wall, mean(np$Value[np$Parameter == "n_leapfrog__"]),
            sum(np$Value[np$Parameter == "divergent__"]), sum(np$Value[np$Parameter == "treedepth__"] >= 10)))
s <- as.data.frame(posterior::summarise_draws(posterior::as_draws(fit), "rhat", "ess_bulk", "ess_tail"))
for (k in names(true)) {
  v <- if (k == "mu") "b_Intercept" else paste0("b_", k, "_Intercept")
  if (!v %in% names(x)) next
  q <- quantile(link[[k]](x[[v]]), c(.5, .025, .975))
  z <- s[s$variable == v, ]
  cat(sprintf("  %-10s true %.2f  posterior %.3f [%.3f, %.3f]  rhat %.3f  ess %.0f / %.0f\n",
              k, true[[k]], q[1], q[2], q[3], z$rhat, z$ess_bulk, z$ess_tail))
}

# One fit of the sigmandt check: row <idx> of cells.csv, 4 chains of
# brm(backend = "cmdstanr"), as a user would run it.
#
#   Rscript fit_cell.R <idx> [warmup] [sampling]
#   env: ST_DIR (the pushed directory), ST_WORK (scratch for this task)
a <- commandArgs(trailingOnly = TRUE)
idx <- as.integer(a[1])
warm <- if (length(a) > 1) as.integer(a[2]) else 500L
DIR <- Sys.getenv("ST_DIR"); WORK <- Sys.getenv("ST_WORK", tempdir())
out <- file.path(DIR, "results"); dir.create(out, showWarnings = FALSE)
cell <- utils::read.csv(file.path(DIR, "cells.csv"), stringsAsFactors = FALSE)[idx, ]
# more draws where the gate is on Rhat itself
samp <- if (length(a) > 2) as.integer(a[3]) else if (cell$what == "article") 1000L else 500L
suppressMessages(pkgload::load_all(file.path(DIR, "tree"), quiet = TRUE))
suppressPackageStartupMessages(library(brms))
softplus <- function(x) log1p(exp(x))

if (cell$what == "article") {
  d <- readRDS(file.path(DIR, "dm.rds"))
} else {
  # The data depend on the seed and on the design cell, so no two fits share one.
  set.seed(1000 * cell$seed + round(1000 * cell$sigmandt) + round(10 * cell$sigmadrift))
  J <- 20L; n <- 200L
  id <- rep(seq_len(J), each = n)
  drift <- rnorm(J, 1.5, 0.5); bnd <- softplus(rnorm(J, 1.1, 0.25)); ndt <- exp(rnorm(J, log(0.25), 0.15))
  sim <- rcogmod_ddm(J * n, drift = -drift[id], boundary = bnd[id], bias = 0.5, ndt = ndt[id],
                     sigmadrift = cell$sigmadrift, sigmandt = cell$sigmandt, poutlier = 0.01)
  d <- data.frame(RT = sim$rt, Error = sim$response, id = id)
}
f <- switch(paste(cell$what, cell$model),
  `article ddm4` = bf(RT | dec(Error) ~ Condition, boundary ~ Condition, bias ~ 1, ndt ~ 1,
                      sigmadrift = 0, sigmabias = 0, sigmandt = 0, family = cogmod_ddm()),
  `article ddm5` = bf(RT | dec(Error) ~ Condition, boundary ~ Condition, bias ~ 1, ndt ~ 1,
                      sigmadrift ~ 1, sigmabias = 0, sigmandt = 0, family = cogmod_ddm()),
  `article ddm5_st0` = bf(RT | dec(Error) ~ Condition, boundary ~ Condition, bias ~ 1, ndt ~ 1,
                          sigmadrift ~ 1, sigmabias = 0, sigmandt ~ 1, family = cogmod_ddm()),
  `recover ddm5_st0` = bf(RT | dec(Error) ~ 1 + (1 | id), boundary ~ 1 + (1 | id), bias ~ 1,
                          ndt ~ 1 + (1 | id), sigmadrift ~ 1, sigmabias = 0, sigmandt ~ 1,
                          poutlier ~ 1, family = cogmod_ddm()))
set.seed(cell$seed)
initf <- cogmod_inits(f, d); invisible(initf(1)); init <- lapply(1:4, initf)
# off the seed: processx < 3.9 tags chains from R's RNG, and two cells sharing
# a tag kill each other's chains (benchmarks/lnr_start/README.md)
set.seed(NULL)
t0 <- Sys.time()
fit <- suppressWarnings(brm(f, data = d, prior = cogmod_priors(f, d), init = init, stanvars = cogmod_stanvars(f),
  chains = 4, cores = 4, warmup = warm, iter = warm + samp, seed = cell$seed, backend = "cmdstanr", refresh = 50,
  silent = 1, output_dir = WORK))
wall <- as.numeric(Sys.time() - t0, units = "secs")
np <- nuts_params(fit)
s <- as.data.frame(posterior::summarise_draws(posterior::as_draws(fit), mean, sd,
  ~stats::quantile(.x, probs = c(.025, .5, .975)), "rhat", "ess_bulk", "ess_tail"))
s <- s[!grepl("^(lp__|lprior|z_|r_)", s$variable), ]
el <- rowSums(rstan::get_elapsed_time(fit$fit))
g <- data.frame(cell, idx = idx, node = Sys.info()[["nodename"]], n = nrow(d), leapfrog = mean(np$Value[np$Parameter == "n_leapfrog__"]),
  divergent = sum(np$Value[np$Parameter == "divergent__"]), maxtree = sum(np$Value[np$Parameter == "treedepth__"] >= 10),
  max_rhat = max(s$rhat, na.rm = TRUE), min_ess = min(s$ess_bulk, na.rm = TRUE), chain_s = sum(el), wall_s = wall, elpd = NA, elpd_se = NA, bad_k = NA)
if (cell$what == "article") {
  L <- loo::loo(log_lik(fit), r_eff = NA)
  g$elpd <- L$estimates["elpd_loo", 1]; g$elpd_se <- L$estimates["elpd_loo", 2]; g$bad_k <- sum(L$diagnostics$pareto_k > .7)
  saveRDS(L$pointwise[, "elpd_loo"], file.path(out, sprintf("loo_%s_%d.rds", cell$model, cell$seed)), version = 2)
}
utils::write.csv(g, file.path(out, sprintf("fit_%03d.csv", idx)), row.names = FALSE)
utils::write.csv(cbind(idx = idx, s), file.path(out, sprintf("pars_%03d.csv", idx)), row.names = FALSE)
cat(sprintf("done %d %s %s seed %d: %.0f s wall, %.0f CPU s in the chains, leapfrog %.1f, div %d, rhat %.3f\n", idx, cell$what, cell$model, cell$seed, wall, g$chain_s, g$leapfrog, g$divergent, g$max_rhat))

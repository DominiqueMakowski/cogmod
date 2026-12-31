# One fit of the DDM-7 recovery study: row <idx> of cells.csv, 4 chains of
# brm(backend = "cmdstanr"), as a user would run it.
#
#   Rscript fit_cell.R <idx> [warmup] [sampling]
#   env: ST_DIR (the pushed directory), ST_WORK (scratch for this task),
#        ST_TRIALS (fewer trials, for a test run)
#        ST_TREE (the package to load, default ST_DIR/tree), ST_OUT (where the
#        results go, default ST_DIR/results) and ST_PRIOR, for a fit outside
#        the study: see below
#
# The prior on sigmabias is wide, normal(0, 1.5) on the logit, close to uniform
# on (0, 1). Any narrower one, the package's default included, then comes from
# reweighting the saved draws (summarise.R), without a second fit. ST_PRIOR
# gives another prior, or with `default` leaves the package's: that is how a
# reweighted prior is checked against a fit under it,
#
#   ST_DIR=benchmarks/ddm7/hpc/push ST_TREE=. ST_PRIOR=default \
#     ST_OUT=benchmarks/ddm7/results/default_prior ST_WORK=<scratch> \
#     Rscript benchmarks/ddm7/hpc/fit_cell.R <idx>
#
# and check_default.R makes the comparison.
a <- commandArgs(trailingOnly = TRUE)
idx <- as.integer(a[1])
warm <- if (length(a) > 1) as.integer(a[2]) else 500L
samp <- if (length(a) > 2) as.integer(a[3]) else 500L
DIR <- Sys.getenv("ST_DIR"); WORK <- Sys.getenv("ST_WORK", tempdir())
out <- Sys.getenv("ST_OUT", file.path(DIR, "results")); dir.create(out, showWarnings = FALSE, recursive = TRUE)
cell <- utils::read.csv(file.path(DIR, "cells.csv"), stringsAsFactors = FALSE)[idx, ]
if (nzchar(Sys.getenv("ST_TRIALS"))) cell$trials <- as.integer(Sys.getenv("ST_TRIALS"))
suppressMessages(pkgload::load_all(Sys.getenv("ST_TREE", file.path(DIR, "tree")), quiet = TRUE))
suppressPackageStartupMessages(library(brms))
softplus <- function(x) log1p(exp(x)); inv_softplus <- function(x) log(expm1(x))

# The data depend on the seed and on the condition, so no two fits share one
set.seed(1000 * cell$seed + 100 * match(cell$design, c("onedrift", "fixbias", "speedacc", "people")) +
           10 * (cell$trials == 4000) + round(10 * cell$sigmabias))
n <- cell$trials
J <- if (cell$design == "people") 20L else 1L
drifts <- switch(cell$design, onedrift = 2, fixbias = c(0.5, 1.5, 2.5, 3.5), c(1.2, 2.4))
bounds <- if (cell$design %in% c("speedacc", "people")) c(0.9, 1.5) else 1.3
id <- rep(seq_len(J), each = n / J)
k <- rep_len(seq_along(drifts), n)
s <- rep_len(rep(seq_along(bounds), each = length(drifts)), n)
off <- function(sd) if (J > 1) stats::rnorm(J, 0, sd)[id] else 0
sim <- rcogmod_ddm(n, drift = -(drifts[k] + off(0.4)), boundary = softplus(inv_softplus(bounds[s]) + off(0.2)),
                   bias = 0.5, ndt = 0.25 * exp(off(0.12)), sigmadrift = 0.6, sigmabias = cell$sigmabias,
                   sigmandt = 0.12, poutlier = 0.02)
d <- data.frame(RT = sim$rt, Error = sim$response, Level = factor(k), Speed = factor(s), id = factor(id))

rhs <- function(x) if (J > 1) paste(x, "+ (1 | id)") else x
f <- do.call(bf, c(
  list(stats::as.formula(paste("RT | dec(Error) ~", rhs(if (length(drifts) > 1) "Level" else "1"))),
       stats::as.formula(paste("boundary ~", rhs(if (length(bounds) > 1) "Speed" else "1"))),
       stats::as.formula(paste("ndt ~", rhs("1")))),
  if (cell$design == "fixbias") list(bias = 0.5) else list(bias ~ 1),
  list(sigmadrift ~ 1, sigmabias ~ 1, sigmandt ~ 1, poutlier ~ 1, family = cogmod_ddm())))
prior <- cogmod_priors(f, d)
at <- prior$class == "Intercept" & prior$dpar == "sigmabias"
stopifnot(sum(at) == 1)
sb_prior <- Sys.getenv("ST_PRIOR", "normal(0, 1.5)")
if (sb_prior != "default") prior$prior[at] <- sb_prior
cat("prior on logit(sigmabias):", prior$prior[at], "\n")

set.seed(cell$seed)
initf <- cogmod_inits(f, d); invisible(initf(1)); init <- lapply(1:4, initf)
# off the seed: processx < 3.9 tags chains from R's RNG, and two cells sharing
# a tag kill each other's chains (benchmarks/lnr_start/README.md)
set.seed(NULL)
t0 <- Sys.time()
fit <- suppressWarnings(brm(f, data = d, prior = prior, init = init, stanvars = cogmod_stanvars(f),
  chains = 4, cores = 4, warmup = warm, iter = warm + samp, seed = cell$seed, backend = "cmdstanr", refresh = 50,
  silent = 1, output_dir = WORK))
wall <- as.numeric(Sys.time() - t0, units = "secs")

# population-level draws on the natural scale, with the truth of each
b <- as.data.frame(posterior::as_draws_matrix(fit, variable = "^b_", regex = TRUE))
at_level <- function(int, dif, i) b[[int]] + if (i > 1) b[[paste0(dif, i)]] else 0
x <- list(); tr <- numeric(0)
# drift towards the correct response, which is the lower boundary
for (i in seq_along(drifts)) { x[[paste0("drift", i)]] <- -at_level("b_Intercept", "b_Level", i); tr <- c(tr, drifts[i]) }
for (i in seq_along(bounds)) { x[[paste0("boundary", i)]] <- softplus(at_level("b_boundary_Intercept", "b_boundary_Speed", i)); tr <- c(tr, bounds[i]) }
for (v in c("bias", "sigmadrift", "sigmabias", "sigmandt", "ndt", "poutlier")) {
  q <- b[[paste0("b_", v, "_Intercept")]]
  if (is.null(q)) next  # bias, where it is fixed
  x[[v]] <- switch(v, sigmadrift = softplus(q), sigmandt = , ndt = exp(q), stats::plogis(q))
  tr <- c(tr, switch(v, bias = 0.5, sigmadrift = 0.6, sigmabias = cell$sigmabias, sigmandt = 0.12, ndt = 0.25, 0.02))
}
names(tr) <- names(x)
np <- nuts_params(fit)
s <- as.data.frame(posterior::summarise_draws(posterior::as_draws(fit), "rhat", "ess_bulk", "ess_tail"))
s <- s[!is.na(s$rhat) & !grepl("^(lp__|lprior|z_|r_|Intercept)", s$variable), ]
sb <- s[s$variable == "b_sigmabias_Intercept", ]
g <- data.frame(cell, idx = idx, node = Sys.info()[["nodename"]],
  leapfrog = mean(np$Value[np$Parameter == "n_leapfrog__"]), divergent = sum(np$Value[np$Parameter == "divergent__"]),
  maxtree = sum(np$Value[np$Parameter == "treedepth__"] >= 10), max_rhat = max(s$rhat), min_ess = min(s$ess_bulk),
  rhat_sigmabias = sb$rhat, ess_sigmabias = sb$ess_bulk,
  chain_s = sum(rowSums(rstan::get_elapsed_time(fit$fit))), wall_s = wall)
saveRDS(list(cell = g, truth = tr, draws = do.call(cbind, x)), file.path(out, sprintf("draws_%03d.rds", idx)), version = 2)
utils::write.csv(g, file.path(out, sprintf("fit_%03d.csv", idx)), row.names = FALSE)
cat(sprintf("done %d %s, %d trials, sigmabias %.1f, seed %d: %.0f s wall, %.0f CPU s in the chains, leapfrog %.1f, div %d, rhat %.3f\n",
            idx, cell$design, cell$trials, cell$sigmabias, cell$seed, wall, g$chain_s, g$leapfrog, g$divergent, g$max_rhat))

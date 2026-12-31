# The step 5 gates from the pulled cells. Run from the package root:
#
#   Rscript benchmarks/ddm_sigmandt/hpc/summarise.R [cells directory]
a <- commandArgs(trailingOnly = TRUE)
dir <- if (length(a)) a[1] else "benchmarks/ddm_sigmandt/results/cells"
rd <- function(p) do.call(rbind, lapply(list.files(dir, p, full.names = TRUE), utils::read.csv))
g <- rd("^fit_"); p <- merge(rd("^pars_"), g[c("idx", "what", "model", "seed", "sigmandt", "sigmadrift")], by = "idx")
softplus <- function(x) log1p(exp(x))

cat("== Does it sample? (gate: Rhat < 1.01, no more divergences than the DDM-5, leapfrog within 2x of it)\n")
x <- g[g$what == "article", ]
print(do.call(rbind, lapply(split(x, x$model), function(z) data.frame(model = z$model[1], fits = nrow(z), leapfrog = round(mean(z$leapfrog), 1),
  divergent = sum(z$divergent), at_max_depth = sum(z$maxtree), worst_rhat = round(max(z$max_rhat), 4), min_ess = round(min(z$min_ess)),
  chain_min = round(mean(z$chain_s) / 240, 1), elpd = round(mean(z$elpd), 1), bad_k = max(z$bad_k)))), row.names = FALSE)
lo <- function(m, s) readRDS(file.path(dir, sprintf("loo_%s_%d.rds", m, s)))
for (m in c("ddm4", "ddm5")) for (s in x$seed[x$model == "ddm5_st0"]) if (file.exists(file.path(dir, sprintf("loo_%s_%d.rds", m, s)))) {
  d <- lo("ddm5_st0", s) - lo(m, s); cat(sprintf("  elpd of ddm5_st0 over %s, seed %d: %.1f (SE %.1f)\n", m, s, sum(d), sqrt(length(d)) * stats::sd(d))) }
print(p[p$what == "article" & p$model == "ddm5_st0" & p$seed == 1, c("variable", "X50.", "X2.5.", "X97.5.", "rhat", "ess_bulk")], row.names = FALSE, digits = 3)

cat("\n== Does it recover? (gate: 95% intervals cover the truth in at least 85% of data sets)\n")
r <- p[p$what == "recover" & p$variable == "b_sigmandt_Intercept", ]
r$cover <- exp(r$X2.5.) < r$sigmandt & exp(r$X97.5.) > r$sigmandt
print(do.call(rbind, lapply(split(r, list(r$sigmandt, r$sigmadrift)), function(z) data.frame(sigmandt = z$sigmandt[1], sigmadrift = z$sigmadrift[1], sets = nrow(z),
  covered = mean(z$cover), median = round(stats::median(exp(z$X50.)), 4), below = sum(exp(z$X97.5.) < z$sigmandt), above = sum(exp(z$X2.5.) > z$sigmandt)))), row.names = FALSE)
h <- g[g$what == "recover", ]
cat(sprintf("  %d fits: worst Rhat %.3f (%d above 1.01), %d with divergences, leapfrog %.0f, %.1f CPU hours in the chains\n",
            nrow(h), max(h$max_rhat), sum(h$max_rhat > 1.01), sum(h$divergent > 0), mean(h$leapfrog), sum(h$chain_s) / 3600))
v <- p[p$what == "recover" & p$variable == "b_sigmadrift_Intercept" & p$sigmadrift > 0, ]
if (nrow(v)) cat(sprintf("  sigmadrift covered in %.0f%% of the sets where it is 0.8, median %.2f\n", 100 * mean(softplus(v$X2.5.) < .8 & softplus(v$X97.5.) > .8), stats::median(softplus(v$X50.))))
r$err <- r$mean - log(r$sigmandt)
cat("  error of the posterior mean of sigmandt, log scale\n")
print(do.call(rbind, lapply(split(r, list(r$sigmandt, r$sigmadrift)), function(z) data.frame(sigmandt = z$sigmandt[1], sigmadrift = z$sigmadrift[1],
  error = round(mean(z$err), 3), se = round(stats::sd(z$err) / sqrt(nrow(z)), 3), posterior_sd = round(mean(z$sd), 3),
  lower_s = round(mean(exp(z$X2.5.)), 3), upper_s = round(mean(exp(z$X97.5.)), 3)))), row.names = FALSE)
q <- p[p$what == "recover" & !is.na(p$rhat) & !grepl("^Intercept", p$variable), ]
cat("  Rhat and ESS by parameter\n")
print(do.call(rbind, lapply(split(q, q$variable), function(z) data.frame(variable = z$variable[1], worst_rhat = round(max(z$rhat), 3),
  above_1.01 = sum(z$rhat > 1.01), min_ess = round(min(z$ess_bulk)), median_ess = round(stats::median(z$ess_bulk))))), row.names = FALSE)

cat("\n== What it costs (chain time compares within a node only)\n")
g$ms_per_gradient <- 1e3 * g$chain_s / (g$leapfrog * ifelse(g$what == "article", 6000, 4000))
g$chain_h <- g$chain_s / 3600; g$wall_h <- g$wall_s / 3600
print(stats::aggregate(cbind(ms_per_gradient, chain_h, wall_h, leapfrog) ~ what + model + node, g, function(z) round(mean(z), 2)), row.names = FALSE)

cat("\n== Against the article's cached models (loo, same trials)\n")
st <- lo("ddm5_st0", 1)
for (m in c("ddm", "ddm5", "lnr", "lba2", "rdm")) {
  e <- readRDS(sprintf("vignettes/models/m_%s.rds", m))$criteria$loo$pointwise[, "elpd_loo"]
  cat(sprintf("  %-5s elpd %.1f; ddm5_st0 is ahead by %.1f (SE %.1f)\n", m, sum(e), sum(st - e), sqrt(length(e)) * stats::sd(st - e)))
}

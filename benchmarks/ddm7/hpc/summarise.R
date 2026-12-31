# The recovery study's tables from the pulled cells. Run from the package root:
#
#   Rscript benchmarks/ddm7/hpc/summarise.R [cells directory]
#
# Every fit used normal(0, 1.5) on logit(sigmabias) (`wide`). The package's
# normal(-1.5, 1.5) (`default`) and the normal(-2, 1) it had until 0.3.7 (`old`)
# are got by weighting each draw by the ratio of the two priors; `ess` is how
# many draws that leaves, and below 100 the row is not worth reading.
a <- commandArgs(trailingOnly = TRUE)
dir <- if (length(a)) a[1] else "benchmarks/ddm7/results/recovery"
F <- lapply(list.files(dir, "^draws_.*rds$", full.names = TRUE), readRDS)
if (!length(F)) stop("no draws_*.rds in ", dir)
wq <- function(x, w, p) { o <- order(x); stats::approx(cumsum(w[o]) - w[o] / 2, x[o], p, rule = 2, ties = "ordered")$y }
rows <- do.call(rbind, lapply(F, function(z) {
  l <- stats::qlogis(z$draws[, "sigmabias"])
  rw <- function(m, sd) exp(stats::dnorm(l, m, sd, log = TRUE) - stats::dnorm(l, 0, 1.5, log = TRUE))
  W <- list(wide = rep(1, length(l)), default = rw(-1.5, 1.5), old = rw(-2, 1))
  do.call(rbind, lapply(names(W), function(p) {
    w <- W[[p]] / sum(W[[p]])
    q <- t(apply(z$draws, 2, wq, w = w, p = c(.025, .5, .975)))
    ml <- sum(w * l)
    data.frame(z$cell[c("design", "trials", "sigmabias", "seed")], prior = p, par = colnames(z$draws), truth = z$truth,
               lo = q[, 1], mid = q[, 2], hi = q[, 3], sd_logit = sqrt(sum(w * (l - ml)^2)),
               ess = min(z$cell$ess_sigmabias, 1 / sum(w^2) * z$cell$ess_sigmabias / length(l)), row.names = NULL)
  }))
}))
g <- do.call(rbind, lapply(F, `[[`, "cell"))
by <- function(d, k, f) do.call(rbind, lapply(split(d, d[k], drop = TRUE, lex.order = TRUE), f))

cat("== Does it sample? (gate: no divergences; Rhat of sigmabias below 1.02)\n")
print(by(g, c("trials", "design"), function(z) data.frame(design = z$design[1], trials = z$trials[1], fits = nrow(z),
  with_div = sum(z$divergent > 0), leapfrog = round(mean(z$leapfrog)), at_max_depth = sum(z$maxtree),
  worst_rhat = round(max(z$max_rhat), 3), rhat_sb = round(max(z$rhat_sigmabias), 3), min_ess_sb = round(min(z$ess_sigmabias)),
  hours = round(mean(z$wall_s) / 3600, 1))), row.names = FALSE)

cat("\n== sigmabias: what the data add. sd_ratio is the posterior SD of its logit over the prior's\n   (gate for calling a design informative: below 0.7 at a true 0.6)\n")
s <- rows[rows$par == "sigmabias", ]; s$prior_sd <- ifelse(s$prior == "old", 1, 1.5)
print(by(s, c("prior", "sigmabias", "trials", "design"), function(z) data.frame(prior = z$prior[1], true = z$truth[1], design = z$design[1],
  trials = z$trials[1], sets = nrow(z), median = round(stats::median(z$mid), 2), lower = round(stats::median(z$lo), 2), upper = round(stats::median(z$hi), 2),
  covered = if (z$truth[1] > 0) round(mean(z$lo < z$truth & z$hi > z$truth), 2) else NA,
  above_0.2 = sum(z$lo > 0.2), sd_ratio = round(stats::median(z$sd_logit / z$prior_sd), 2), ess = round(min(z$ess)))), row.names = FALSE)

cat("\n== The other parameters: coverage of the 95% interval and median error (gate: covered in at least 85%)\n")
o <- rows[rows$par %in% c("ndt", "bias", "sigmandt", "sigmadrift"), ]; o$err <- o$mid - o$truth
print(by(o, c("prior", "par", "sigmabias", "trials", "design"), function(z) data.frame(prior = z$prior[1], par = z$par[1], true_sb = z$sigmabias[1],
  design = z$design[1], trials = z$trials[1], covered = round(mean(z$lo < z$truth & z$hi > z$truth), 2), error = round(stats::median(z$err), 3),
  half_width = round(stats::median(z$hi - z$lo) / 2, 3))), row.names = FALSE)

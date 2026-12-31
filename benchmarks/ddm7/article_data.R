# Is sigmabias weakly identified in the decision-making article's data, or is it
# only small there? The DDM-7's likelihood on those data (3 participants of
# speed_acc, drift and boundary by Condition), no priors, sigmabias held at values
# along its range and the rest refitted. Then the same on data simulated from the
# fit with sigmabias put at a known value: what a real one would have looked like.
# The package's Stan code through stanli, one run per argument, 1 to 2 minutes
# ("data" first: the others simulate from its fit):
#
#   Rscript benchmarks/ddm7/article_data.R data
#   for x in 0 0.3 0.6; do Rscript benchmarks/ddm7/article_data.R $x 1 & done; wait
x <- commandArgs(TRUE); seed <- if (length(x) > 1) as.integer(x[2]) else 1L
suppressMessages(pkgload::load_all(".", quiet = TRUE)); suppressPackageStartupMessages(library(stanli))
data(speed_acc, package = "rtdists")
d <- speed_acc[as.integer(as.character(speed_acc$id)) %in% 1:3 & speed_acc$rt <= 2, ]
Y <- d$rt; dec <- as.integer(as.character(d$response) != as.character(d$stim_cat))
g <- 1L + (d$condition == "speed"); n <- length(Y)
code <- paste0("functions {\n", cogmod_ddm_stanvars()[[1]]$scode, "}
data { int N; vector[N] Y; array[N] int dec; array[N] int g; }
parameters { vector[2] mu; vector[2] a; real w; real sv; real sb; real st; real nd; real po; }
model { for (n in 1:N) target += cogmod_ddm_lpdf(Y[n] | mu[g[n]], exp(a[g[n]]), inv_logit(w), exp(sv),
                                  inv_logit(sb), exp(st), exp(nd), inv_logit(po), dec[n]); }")
nm <- c("mu1", "mu2", "a1", "a2", "w", "sv", "sb", "st", "nd", "po")
nat <- function(q) c(q[1:2], exp(q[3:4]), plogis(q[5]), exp(q[6]), plogis(q[7]), exp(q[8:9]), plogis(q[10]))
# rows: sigmabias held at each value (0 as logit -9), then free
profile <- function(Y, dec, g, start) {
  m <- stanli_model(code = code, threads_per_chain = 1, data = list(N = length(Y), Y = Y, dec = dec, g = g))
  memo <- new.env(); memo$q <- NA
  G <- function(q) { if (!identical(q, memo$q)) { memo$g <- log_prob_grad(m, q); memo$q <- q }; memo$g }
  fit <- function(sb, q) {
    fr <- if (is.na(sb)) rep(TRUE, 10) else nm != "sb"; if (!is.na(sb)) q[7] <- sb
    full <- function(z) { q[fr] <- z; q }
    # two starts, off the last fit, where nlminb() can stop at once
    o <- lapply(c(0.03, -0.1), function(e) nlminb(q[fr] + e,
      function(z) { v <- -G(full(z))$lp; if (is.finite(v)) v else 1e9 },
      function(z) -G(full(z))$grad[fr], control = list(iter.max = 100, rel.tol = 1e-9)))
    o <- o[[which.min(vapply(o, `[[`, 0, "objective"))]]; list(q = full(o$par), ll = -o$objective) }
  held <- if (x[1] == "data") c(0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8) else c(0, 0.3, 0.6); out <- list(); q <- start
  for (s in held) { f <- fit(if (s == 0) -9 else qlogis(s), q); q <- f$q; out[[length(out) + 1]] <- f }
  b <- which.max(vapply(out, `[[`, 0, "ll")); out[[length(out) + 1]] <- fit(NA, replace(out[[b]]$q, 7, qlogis(max(held[b], 0.05))))
  r <- t(vapply(out, function(f) c(loglik = f$ll - out[[1]]$ll, setNames(nat(f$q), nm)), numeric(11)))
  rownames(r) <- c(paste("held", held), "free"); list(table = r, q0 = out[[1]]$q) }
start <- c(-2.5, -2.5, log(1.4), log(0.9), 0, log(0.6), -2, log(0.12), log(0.3), qlogis(0.01))
if (x[1] == "data") {
  p <- profile(Y, dec, g, start); cat(sprintf("the article's data: %d trials, %d errors\n", n, sum(dec)))
} else {
  # the truth is the fit to the data with sigmabias 0, copied from the "data" run
  sb <- as.numeric(x[1]); th <- dget("benchmarks/ddm7/results/article_fit.R"); set.seed(1000 * seed + round(100 * sb))
  s <- rcogmod_ddm(n, unname(th[1:2])[g], unname(th[3:4])[g], th[["w"]], th[["nd"]], sigmadrift = th[["sv"]], sigmabias = sb,
                   sigmandt = th[["st"]], poutlier = th[["po"]])
  p <- profile(s$rt, as.integer(s$response), g, start)
  cat(sprintf("simulated from that fit with sigmabias %.2f, seed %d: %d trials, %d errors\n", sb, seed, n, sum(s$response)))
}
options(width = 200); print(round(p$table, 3))
if (x[1] == "data") dput(p$table[1, -1], "benchmarks/ddm7/results/article_fit.R")

# What do the data of fit.R say about sigmabias, before any prior? The DDM-7's
# likelihood (the package's Stan code through stanli, priors stripped) at the
# truth, at its maximum, and with sigmabias held at values along its range and
# everything else refitted. Under a minute per seed:
#
#   Rscript benchmarks/ddm7/profile.R <seed> [trials]
a <- commandArgs(TRUE); seed <- as.integer(a[1]); N <- if (length(a) > 1) as.integer(a[2]) else 1000L
suppressMessages(pkgload::load_all(".", quiet = TRUE))
suppressPackageStartupMessages({library(brms); library(stanli)})
true <- c(mu = 2, boundary = 1.3, bias = 0.5, sigmadrift = 0.6, sigmabias = 0.6,
          sigmandt = 0.12, ndt = 0.25, poutlier = 0.02)
set.seed(seed)
r <- rcogmod_ddm(N, true[["mu"]], true[["boundary"]], true[["bias"]], true[["ndt"]],
                 sigmadrift = true[["sigmadrift"]], sigmabias = true[["sigmabias"]],
                 sigmandt = true[["sigmandt"]], poutlier = true[["poutlier"]])
d <- data.frame(RT = r$rt, Error = r$response)
f <- bf(RT | dec(Error) ~ 1, boundary ~ 1, bias ~ 1, sigmadrift ~ 1, sigmabias ~ 1,
        sigmandt ~ 1, ndt ~ 1, poutlier ~ 1, family = cogmod_ddm())
code <- strsplit(paste(as.character(make_stancode(f, d, stanvars = cogmod_stanvars(f))), collapse = "\n"), "\n")[[1]]
code <- code[!grepl("^ *(lprior \\+=|- [0-9]+ \\* student_t|target \\+= lprior)", code)]
sd <- make_standata(f, d, stanvars = cogmod_stanvars(f))
m <- stanli_model(code = paste(code, collapse = "\n"), data = lapply(unclass(sd), identity), threads_per_chain = 1)

par <- sub(";.*", "", sub("^ *real ", "", grep("^ *real Intercept", code, value = TRUE)))
dp <- ifelse(par == "Intercept", "mu", sub("Intercept_", "", par))
sp <- function(q) log1p(exp(q)); isp <- function(p) log(expm1(p))
inv <- list(mu = identity, boundary = sp, bias = plogis, sigmadrift = sp, sigmabias = plogis,
            sigmandt = exp, ndt = exp, poutlier = plogis)[dp]
fwd <- list(mu = identity, boundary = isp, bias = qlogis, sigmadrift = isp, sigmabias = qlogis,
            sigmandt = log, ndt = log, poutlier = qlogis)[dp]
q0 <- mapply(function(g, x) g(x), fwd, true[dp]); names(q0) <- dp
G <- function(q) log_prob_grad(m, unname(q))
r_ll <- sum(dcogmod_ddm(d$RT, 2, 1.3, 0.5, 0.25, response = d$Error, sigmadrift = 0.6, sigmabias = 0.6,
                        sigmandt = 0.12, poutlier = 0.02, log = TRUE))
cat(sprintf("seed %d, %d trials: log-likelihood at the truth %.3f, from dcogmod_ddm() %.3f\n", seed, N, G(q0)$lp, r_ll))
# from three starts: nlminb() can stop at once from the truth
starts <- list(q0, q0 + 0.1, q0 - c(0.1, 0.2)[seq_along(q0) %% 2 + 1])
best <- function(hold) {
  free <- setdiff(dp, names(hold)); q <- q0; q[names(hold)] <- hold
  full <- function(z) { q[free] <- z; q }
  fits <- lapply(starts, function(s) nlminb(s[free],
    function(z) { v <- -G(full(z))$lp; if (is.finite(v)) v else 1e8 },
    function(z) { g <- -G(full(z))$grad; names(g) <- dp; g[free] }, control = list(iter.max = 150)))
  o <- fits[[which.min(vapply(fits, `[[`, 0, "objective"))]]
  q <- full(o$par)
  c(loglik = -o$objective, mapply(function(g, x) g(x), inv, q)[names(true)])
}
grid <- c(0.02, 0.12, 0.3, 0.45, 0.6, 0.75, 0.9)
out <- rbind(maximum = best(numeric(0)), t(sapply(grid, function(s) best(c(sigmabias = qlogis(s))))))
rownames(out)[-1] <- paste("held at", grid)
options(width = 200); print(round(out, 3))

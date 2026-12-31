# What an estimated sigmabias or sigmandt costs per gradient when it sits close
# to zero, as under a prior concentrated there, against fixing it in bf().
# stanli, 1,000 trials simulated with both ranges at 0 and sigmadrift 0.6; each
# row holds the ranges at one pair of values and moves the other parameters over
# 20 points. A few minutes:
#
#   Rscript benchmarks/ddm7/near_zero_cost.R
suppressMessages({ source("benchmarks/gradient_programs.R"); gp_load(".") })
tr <- c(mu = 2, boundary = 1.3, bias = .5, sigmadrift = .6, ndt = .25, poutlier = .02)
gp_data <- function(fam, n, seed, extremes) {
  set.seed(seed)
  r <- rcogmod_ddm(n, tr[["mu"]], tr[["boundary"]], tr[["bias"]], tr[["ndt"]],
                   sigmadrift = tr[["sigmadrift"]], poutlier = tr[["poutlier"]])
  data.frame(RT = r$rt, Error = as.integer(r$response))
}
suppressPackageStartupMessages(library(stanli))
fam <- cogmod_ddm()
fwd <- function(l, x) switch(l, identity = x, log = log(x), logit = qlogis(x),
                             softplus = log(expm1(x)), stop(l))
# every dpar is an intercept on its link scale, in the order of the parameters block
build <- function(key) {
  p <- gp_program(key, n = 1000, extremes = FALSE)
  par <- sub("^real (Intercept(_[a-z]+)?);.*", "\\1",
             grep("^real Intercept", trimws(strsplit(sub("^.*\nparameters \\{", "", p$code), "\n")[[1]]), value = TRUE))
  dp <- ifelse(par == "Intercept", "mu", sub("Intercept_", "", par))
  lk <- vapply(dp, function(k) if (k == "mu") fam$link else fam[[paste0("link_", k)]], "")
  m <- stanli_model(code = p$code, data = p$standata, threads_per_chain = 1)
  list(dp = dp, lk = lk, f = function(q) { g <- log_prob_grad(m, q); c(g$lp, g$grad) })
}
M <- lapply(c(ddm5 = "cogmod_ddm5", st0 = "cogmod_ddm6_st0", sw = "cogmod_ddm6_sw", both = "cogmod_ddm"), build)
set.seed(1); J <- lapply(1:20, function(i) rnorm(8, 0, .1))
point <- function(m, sb, st0, j) {
  q <- mapply(fwd, m$lk, c(tr, sigmabias = sb, sigmandt = st0)[m$dp])
  jj <- J[[j]][seq_along(q)]; jj[m$dp %in% c("sigmabias", "sigmandt")] <- 0
  q + jj
}
time1 <- function(m, sb, st0) {
  blk <- function(n) for (i in seq_len(n)) m$f(point(m, sb, st0, (i - 1) %% 20 + 1))
  blk(20); n <- 20
  repeat { s <- system.time(blk(n))[["elapsed"]]; if (s > .25) break; n <- n * 2 }
  1e3 * median(replicate(7, system.time(blk(n))[["elapsed"]] / n))
}
cat(sprintf("%-20s %7s %14s %14s %14s   ms per gradient (multiple of the DDM-5)\n",
            "sigmabias, sigmandt", "DDM-5", "+ sigmandt", "+ sigmabias", "both"))
for (s in list(c(.3, .12), c(.12, .05), c(.02, .005), c(1e-3, 1e-4), c(1e-6, 1e-7), c(1e-9, 1e-12))) {
  base <- time1(M$ddm5, s[1], s[2])
  r <- c(time1(M$st0, s[1], s[2]), time1(M$sw, s[1], s[2]), time1(M$both, s[1], s[2]))
  cat(sprintf("%-20s %7.2f %7.2f (%4.1fx) %7.2f (%4.1fx) %7.2f (%4.1fx)\n",
              sprintf("%g, %g", s[1], s[2]), base, r[1], r[1] / base, r[2], r[2] / base, r[3], r[3] / base))
}

# One brms program with the rules cogmod had before ("now", fixed_rules.R) and
# with the package's per-trial ones ("new"): does stanli map the trial loop, do values and gradients agree,
# what does a gradient cost. 1,000 trials simulated at `tr`, 20 points near it.
#
#   Rscript benchmarks/ddm7/engines.R <scratch> <key> stanli
#   Rscript benchmarks/ddm7/engines.R <scratch> <key> cmdstan now|new <processes>
#
# <key>: cogmod_ddm6_st0, cogmod_ddm6_sw or cogmod_ddm. The cmdstan runs compile
# side by side and then time one after another, once <processes> of them are
# ready; empty <scratch>/prog first.
a <- commandArgs(TRUE); S <- a[1]; key <- a[2]; eng <- a[3]
options(rcpp.cache.dir = file.path(S, paste0("rcpp_", key, "_", a[4]))); source("benchmarks/gradient_programs.R"); gp_load("."); ns <- asNamespace("cogmod"); source("benchmarks/ddm7/fixed_rules.R")
fixed <- gp_fixed(key); tr <- c(mu = 2, boundary = 1.3, bias = .5, sigmadrift = .6, sigmabias = .3, sigmandt = .12, ndt = .25, poutlier = .02); N <- 1000
gp_data <- function(fam, n, seed, extremes) { set.seed(seed); z <- function(k) if (k %in% names(fixed)) 0 else tr[[k]]
  r <- rcogmod_ddm(n, tr[["mu"]], tr[["boundary"]], tr[["bias"]], tr[["ndt"]], sigmadrift = z("sigmadrift"), sigmabias = z("sigmabias"), sigmandt = z("sigmandt"), poutlier = tr[["poutlier"]])
  data.frame(RT = r$rt, Error = as.integer(r$response)) }
p <- gp_program(key, n = N, extremes = FALSE); pre <- ns$.DDM_STAN_PRELUDE; stopifnot(grepl(pre, p$code, fixed = TRUE)); now <- fixed_swap(p$code); stopifnot(now != p$code)
codes <- list(now = now, new = p$code)
# unconstrained point: every dpar is an intercept on its link scale
fam <- cogmod_ddm(); par <- sub("^real (Intercept(_[a-z]+)?);.*", "\\1", grep("^real Intercept", trimws(strsplit(sub("^.*\nparameters \\{", "", p$code), "\n")[[1]]), value = TRUE))
dp <- ifelse(par == "Intercept", "mu", sub("Intercept_", "", par)); lk <- vapply(dp, function(k) if (k == "mu") fam$link else fam[[paste0("link_", k)]], ""); fwd <- function(l, x) switch(l, identity = x, log = log(x), logit = qlogis(x), softplus = log(expm1(x)), stop(l))
q0 <- mapply(fwd, lk, tr[dp]); set.seed(1); Q <- lapply(1:20, function(i) q0 + rnorm(length(q0), 0, .1))
blk <- function(f, n) for (i in seq_len(n)) f(Q[[(i - 1) %% 20 + 1]])
cost <- function(f) { n <- 4; repeat { s <- system.time(blk(f, n))[["elapsed"]]; if (s > .2) break; n <- n * 2 }; n }
if (eng == "stanli") { Sys.setenv(STANLI_EXECUTION_REPORT = "1", STANLI_REGION_MAP_DIAGNOSTICS = "1"); suppressPackageStartupMessages(library(stanli))
  F <- lapply(codes, function(co) { m <- stanli_model(code = co, data = p$standata, threads_per_chain = 1); function(q) { g <- log_prob_grad(m, q); c(g$lp, g$grad) } })
  for (f in F) f(Q[[1]])
  n <- lapply(F, cost); tm <- t(sapply(1:9, function(r) sapply(sample(names(F)), function(e) 1e3 * system.time(blk(F[[e]], n[[e]]))[["elapsed"]] / n[[e]])[names(F)]))
  A <- lapply(F, function(f) sapply(Q, f)); cat(sprintf("RESULT %s stanli: now %.2f ms, new %.2f ms, new/now %.2f [%.2f, %.2f]; lp gap %.1e; gradient gap %.1e; finite %s\n", key, median(tm[, 1]), median(tm[, 2]), median(tm[, 2] / tm[, 1]), min(tm[, 2] / tm[, 1]), max(tm[, 2] / tm[, 1]), max(abs(A$now[1, ] - A$new[1, ])), max(abs(A$now[-1, ] - A$new[-1, ]) / pmax(1, abs(A$now[-1, ]))), all(is.finite(A$new))))
} else { w <- a[4]; dir <- file.path(S, "prog", paste0(key, "_", w)); dir.create(dir, FALSE, TRUE); st <- file.path(dir, "m.stan"); writeLines(codes[[w]], st)
  m <- gp_methods(gp_compile(st), p$standata, NA); f <- function(q) { g <- m$fit$grad_log_prob(q); c(attr(g, "log_prob"), as.numeric(g)) }
  A <- sapply(Q, f); file.create(file.path(S, "prog", paste0(key, "_", w, ".ready"))); jobs <- as.integer(a[5]); lst <- function(x) sort(list.files(file.path(S, "prog"), paste0("\\.", x, "$"))); while (length(lst("ready")) < jobs) Sys.sleep(.5)
  me <- match(paste0(key, "_", w, ".ready"), lst("ready")); while (length(lst("done")) < me - 1) Sys.sleep(.2)
  n <- cost(f); tm <- replicate(9, 1e3 * system.time(blk(f, n))[["elapsed"]] / n); file.create(file.path(S, "prog", paste0(key, "_", w, ".done")))
  saveRDS(A, file.path(dir, "A.rds")); cat(sprintf("RESULT %s cmdstan %s: %.2f ms [%.2f, %.2f]\n", key, w, median(tm), min(tm), max(tm))) }

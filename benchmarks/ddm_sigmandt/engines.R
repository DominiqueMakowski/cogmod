# The brms program of every DDM configuration in CmdStan and stanli: does the
# trial loop map, do the engines agree, what does a gradient cost, and is it
# finite far from the data. Run from the repository root, one process per
# program so that they compile side by side; they then time one after another:
#
#   for p in cogmod_ddm4 cogmod_ddm5 cogmod_ddm6_st0 cogmod_ddm6_sw cogmod_ddm; do
#     Rscript benchmarks/ddm_sigmandt/engines.R --key $p --dir <scratch> & done; wait
#
#   --key   one program of benchmarks/gradient_programs.R
#   --dir   shared scratch directory, empty at the start (barrier files, output)
#   --n     simulated trials (1000); --reps timing blocks (15)
#   --wait  how many programs to wait for before timing (5)
source("benchmarks/gradient_programs.R")
opt <- gp_args(list(key = "", dir = "", pkg = ".", n = 1000L, reps = 15L, wait = 5L))
stopifnot(nzchar(opt$key), nzchar(opt$dir))
dir.create(opt$dir, recursive = TRUE, showWarnings = FALSE)
options(rcpp.cache.dir = file.path(tempdir(), "rcpp"))
gp_load(opt$pkg)
Sys.setenv(STANLI_EXECUTION_REPORT = "1", STANLI_REGION_MAP_DIAGNOSTICS = "1")
suppressPackageStartupMessages(library(stanli))
em <- gp_emit(file.path(opt$dir, opt$key), opt$key, n = opt$n, extremes = FALSE)
p <- gp_program(opt$key, n = opt$n, extremes = FALSE)
m <- gp_methods(gp_compile(em$stan), em$data, em$init)
sm <- stanli_model(code = p$code, data = p$standata, threads_per_chain = 1)
f <- list(cmdstan = function(q) { g <- m$fit$grad_log_prob(q); list(lp = attr(g, "log_prob"), grad = as.numeric(g)) },
          stanli = function(q) { g <- log_prob_grad(sm, q); list(lp = g$lp, grad = as.numeric(g$grad)) })
np <- length(m$up0); set.seed(1)
near <- lapply(1:20, function(i) m$up0 + rnorm(np, 0, .1))
far <- lapply(1:400, function(i) m$up0 + rnorm(np, 0, c(1.5, 3, 6)[i %% 3 + 1]))
get <- function(e, q) tryCatch(f[[e]](q), error = function(err) list(lp = NA_real_, grad = NA_real_))
gap <- function(Q) { r <- vapply(Q, function(q) { a <- get("cmdstan", q); b <- get("stanli", q)
  c(a$lp, all(is.finite(a$grad)), b$lp, all(is.finite(b$grad)), abs(a$lp - b$lp) / max(1, abs(a$lp)), max(abs(a$grad - b$grad) / pmax(1, abs(a$grad)))) }, numeric(6))
  ok <- is.finite(r[1, ]) & is.finite(r[3, ])
  sprintf("lp finite %d/%d, of those gradient not finite: cmdstan %d, stanli %d; engines differ by lp %.1e, gradient %.1e (relative)", sum(ok), length(Q),
          sum(ok & !r[2, ]), sum(ok & !r[4, ]), max(r[5, ok]), max(r[6, ok & r[2, ] & r[4, ]])) }
res <- c(sprintf("%s near: %s", opt$key, gap(near)), sprintf("%s far:  %s", opt$key, gap(far)))
file.create(file.path(opt$dir, paste0(opt$key, ".ready")))
while (length(list.files(opt$dir, "\\.ready$")) < opt$wait) Sys.sleep(1)
turn <- match(opt$key, sort(sub("\\.ready$", "", list.files(opt$dir, "\\.ready$"))))
while (length(list.files(opt$dir, "\\.done$")) < turn - 1) Sys.sleep(.5)
blk <- function(e, n) for (i in seq_len(n)) f[[e]](near[[(i - 1) %% 20 + 1]])
B <- vapply(names(f), function(e) { n <- 4; repeat { s <- system.time(blk(e, n))[["elapsed"]]; if (s > .15) return(ceiling(n * .3 / s)); n <- n * 2 } }, 0)
tm <- t(vapply(seq_len(opt$reps), function(r) vapply(sample(names(f)), function(e) 1000 * system.time(blk(e, B[[e]]))[["elapsed"]] / B[[e]], 0)[names(f)], numeric(2)))
res <- c(res, sprintf("%s cost: cmdstan %.3f ms, stanli %.3f ms, stanli / cmdstan %.2f [%.2f, %.2f]", opt$key, median(tm[, 1]), median(tm[, 2]),
                      median(tm[, 2] / tm[, 1]), min(tm[, 2] / tm[, 1]), max(tm[, 2] / tm[, 1])))
file.create(file.path(opt$dir, paste0(opt$key, ".done")))
writeLines(res, file.path(opt$dir, paste0(opt$key, ".txt"))); cat(paste0("RESULT ", res), sep = "\n")

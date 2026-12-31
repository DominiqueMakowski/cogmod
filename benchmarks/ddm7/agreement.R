# The rules cogmod had before ("now", fixed_rules.R) and the package's per-trial
# ones ("new") against .ddm_ldens_var(), on the cells of
# benchmarks/ddm_sigmandt/agreement.R that have a range open. Under a minute:
#
#   Rscript benchmarks/ddm7/agreement.R <scratch> stan &
#   for i in 0 1 2 3 4 5 6; do Rscript benchmarks/ddm7/agreement.R <scratch> ref $i 7 & done; wait
#   Rscript benchmarks/ddm7/agreement.R <scratch> report
a <- commandArgs(TRUE); S <- a[1]
cells <- function() { G <- list()
  G$plan <- expand.grid(t = c(.03, .06, .1, .2, .3, .45, .7, 1.5, 2.5), v = c(-3, -1, 1, 3), a = c(.8, 1.3, 2), w = c(.25, .5, .75), sv = c(0, 1), st0 = c(0, 1e-10, 1e-6, .03, .08, .15, .3), sb = c(0, .3, .7), k = 0)
  G$tests <- rbind(expand.grid(t = c(.02, .1, .25, .35, .5, .8, 1.2, 3.85), v = c(-1.5, 0, .8), a = c(.6, 1.2, 2), w = c(.05, .3, .5, .7, .95), sv = c(0, .8), st0 = c(0, .08), sb = c(0, .5), k = 0:1), expand.grid(t = c(.025, .16, .2), v = .5, a = .5, w = c(.1, .3), sv = c(0, .3), st0 = c(.16, .2), sb = c(0, .5), k = 0:1))
  set.seed(11); n <- 6000
  G$prior <- data.frame(t = exp(runif(n, log(.02), log(4))), v = rnorm(n, 0, 2.5), a = log1p(exp(rnorm(n, 1, 1))), w = plogis(rnorm(n, 0, .8)), sv = log1p(exp(rnorm(n, 0, 1))) * rbinom(n, 1, .7), st0 = exp(rnorm(n, -3, 1)) * rbinom(n, 1, .8), sb = plogis(rnorm(n, -2, 1)) * rbinom(n, 1, .5), k = rbinom(n, 1, .5))
  G$corners <- data.frame(t = exp(runif(n, log(1e-6), log(60))), v = rnorm(n, 0, 8), a = exp(rnorm(n, 0, 2)), w = plogis(rnorm(n, 0, 6)), sv = exp(rnorm(n, 0, 1.5)) * rbinom(n, 1, .7), st0 = exp(rnorm(n, -5, 6)) * rbinom(n, 1, .8), sb = plogis(rnorm(n, 0, 4)) * rbinom(n, 1, .5), k = rbinom(n, 1, .5))
  d <- do.call(rbind, Map(function(x, g) cbind(x[c("t", "v", "a", "w", "sv", "sb", "st0", "k")], g = g), G, names(G))); d <- d[d$st0 > 0 | d$sb > 0, ]; rownames(d) <- NULL
  d$kind <- ifelse(d$sb == 0, "st0", ifelse(d$st0 == 0, "sw", "both")); d }
d <- cells()
if (a[2] == "stan") { suppressMessages(pkgload::load_all(".", quiet = TRUE)); source("benchmarks/ddm7/fixed_rules.R")
 for (w in c("new", "now")) { fun <- cogmod_ddm_stanvars()[[1]]$scode; if (w == "now") fun <- fixed_swap(fun)
  code <- paste0("functions {\n", fun, "}\ndata { int N; vector[N] t; vector[N] v; vector[N] a; vector[N] w; vector[N] sv; vector[N] sb; vector[N] st0; array[N] int k; }
generated quantities { vector[N] ld; for (n in 1:N) ld[n] = cogmod_ddm_lpdf(t[n] | v[n], a[n], w[n], sv[n], sb[n], st0[n], 0, 0, k[n]); }")
  f <- file.path(S, paste0("agree_", w, ".stan")); writeLines(code, f); m <- cmdstanr::cmdstan_model(f, dir = S, quiet = TRUE)
  fit <- m$sample(c(list(N = nrow(d)), as.list(d[1:8])), fixed_param = TRUE, chains = 1, iter_sampling = 1, refresh = 0, sig_figs = 17, show_messages = FALSE); saveRDS(as.numeric(fit$draws("ld", format = "draws_matrix")), file.path(S, paste0("agree_", w, ".rds"))) }
} else if (a[2] == "ref") { i <- as.integer(a[3]); n <- as.integer(a[4]); suppressMessages(pkgload::load_all(".", quiet = TRUE)); ix <- which((seq_len(nrow(d)) - 1) %% n == i); r <- numeric(length(ix)); x <- d[ix, ]
  for (z in split(seq_along(ix), list(x$kind, seq_along(ix) %/% 1000), drop = TRUE)) r[z] <- cogmod:::.ddm_ldens_var(list(t = x$t[z], drift = x$v[z], boundary = x$a[z], bias = x$w[z], response = x$k[z], sigmadrift = x$sv[z], sigmabias = x$sb[z], sigmandt = x$st0[z]), nodes = if (x$kind[z][1] == "both") 32 else 40); saveRDS(list(ix = ix, r = r), file.path(S, sprintf("ref_%d.rds", i)))
} else { d$r <- NA; for (f in list.files(S, "^ref_\\d+\\.rds$", full.names = TRUE)) { q <- readRDS(f); d$r[q$ix] <- q$r }; stopifnot(!anyNA(d$r))
  for (w in c("now", "new")) d[[w]] <- readRDS(file.path(S, paste0("agree_", w, ".rds")))
  cat("NaN or +Inf, new:", sum(is.nan(d$new) | d$new == Inf), "of", nrow(d), "; finite in R (above -600) but -Inf or floored in Stan, new / now:", sum(d$r > -600 & d$new < d$r - 100), "/", sum(d$r > -600 & d$now < d$r - 100), "\n")
  for (g in unique(d$g)) for (k in c("st0", "sw", "both")) { x <- d[d$g == g & d$kind == k, ]; b <- is.finite(x$r) & x$r > -12; e <- function(w) { q <- abs(x[[w]] - x$r)[b]; sprintf("max %.1e 99%% %.1e >1e-5 %4d", max(q), quantile(q, .99), sum(!(q <= 1e-5))) }; cat(sprintf("%-7s %-4s n %5d | now %s | new %s\n", g, k, sum(b), e("now"), e("new"))) }
  y <- d[d$g != "corners" & is.finite(d$r) & d$r > -12, ]; y$err <- y$new - y$r; print(head(y[order(-abs(y$err)), ], 8), digits = 3, row.names = FALSE) }

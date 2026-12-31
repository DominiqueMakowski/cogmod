# Agreement of the Stan density with .ddm_ldens_var() (40 nodes) over 31,000
# cells: the plan's grid, the package tests', draws like a prior's, and far
# corners. One compiled program, about 2 minutes.
#
#   Rscript benchmarks/ddm_sigmandt/agreement.R <scratch directory>
a <- commandArgs(TRUE); S <- a[1]
suppressMessages(pkgload::load_all(".", quiet = TRUE)); ns <- asNamespace("cogmod")
code <- paste0("functions {\n", cogmod_ddm_stanvars()[[1]]$scode, "}\ndata { int N; vector[N] t; vector[N] v; vector[N] a; vector[N] w; vector[N] sv; vector[N] sb; vector[N] st0; array[N] int k; }
generated quantities { vector[N] ld; for (n in 1:N) ld[n] = cogmod_ddm_lpdf(t[n] | v[n], a[n], w[n], sv[n], sb[n], st0[n], 0, 0, k[n]); }")
f <- file.path(S, "agreement.stan"); writeLines(code, f); m <- cmdstanr::cmdstan_model(f, dir = tempdir(), quiet = TRUE)
G <- list()
G$plan <- expand.grid(t = c(.03, .06, .1, .2, .3, .45, .7, 1.5, 2.5), v = c(-3, -1, 1, 3), a = c(.8, 1.3, 2), w = c(.25, .5, .75), sv = c(0, 1), st0 = c(0, 1e-10, 1e-6, .03, .08, .15, .3), sb = c(0, .3, .7), k = 0)
G$tests <- rbind(expand.grid(t = c(.02, .1, .25, .35, .5, .8, 1.2, 3.85), v = c(-1.5, 0, .8), a = c(.6, 1.2, 2), w = c(.05, .3, .5, .7, .95), sv = c(0, .8), st0 = c(0, .08), sb = c(0, .5), k = 0:1),
  expand.grid(t = c(.025, .16, .2), v = .5, a = .5, w = c(.1, .3), sv = c(0, .3), st0 = c(.16, .2), sb = c(0, .5), k = 0:1))
set.seed(11); n <- 6000
G$prior <- data.frame(t = exp(runif(n, log(.02), log(4))), v = rnorm(n, 0, 2.5), a = log1p(exp(rnorm(n, 1, 1))), w = plogis(rnorm(n, 0, .8)), sv = log1p(exp(rnorm(n, 0, 1))) * rbinom(n, 1, .7), st0 = exp(rnorm(n, -3, 1)) * rbinom(n, 1, .8), sb = plogis(rnorm(n, -2, 1)) * rbinom(n, 1, .5), k = rbinom(n, 1, .5))
G$corners <- data.frame(t = exp(runif(n, log(1e-6), log(60))), v = rnorm(n, 0, 8), a = exp(rnorm(n, 0, 2)), w = plogis(rnorm(n, 0, 6)), sv = exp(rnorm(n, 0, 1.5)) * rbinom(n, 1, .7), st0 = exp(rnorm(n, -5, 6)) * rbinom(n, 1, .8), sb = plogis(rnorm(n, 0, 4)) * rbinom(n, 1, .5), k = rbinom(n, 1, .5))
d <- do.call(rbind, Map(function(x, g) cbind(x[c("t", "v", "a", "w", "sv", "sb", "st0", "k")], g = g), G, names(G)))
fit <- m$sample(c(list(N = nrow(d)), as.list(d[1:8])), fixed_param = TRUE, chains = 1, iter_sampling = 1, refresh = 0, sig_figs = 17, show_messages = FALSE)
d$stan <- as.numeric(fit$draws("ld", format = "draws_matrix"))
d$kind <- ifelse(d$sb == 0, ifelse(d$st0 == 0, "none", "st0"), ifelse(d$st0 == 0, "sw", "both"))
d$i <- seq_len(nrow(d)); d$r <- NA; for (z in split(d, list(d$kind, d$i %/% 1000), drop = TRUE)) d$r[z$i] <- ns$.ddm_ldens_var(with(z, list(t = t, drift = v, boundary = a, bias = w, response = k, sigmadrift = sv, sigmabias = sb, sigmandt = st0)), nodes = 40)
saveRDS(d, file.path(S, "agreement.rds"))
cat("NaN or +Inf on the Stan side:", sum(is.nan(d$stan) | d$stan == Inf), "of", nrow(d), "\n")
for (g in names(G)) for (k in c("none", "st0", "sw", "both")) { x <- d[d$g == g & d$kind == k, ]; b <- is.finite(x$r) & x$r > -12; e <- abs(x$stan - x$r); re <- e / pmax(1, abs(x$r)); o <- !b & is.finite(x$r) & is.finite(x$stan)
  cat(sprintf("%-7s %-4s body %5d: max %.1e  99.9%% %.1e  99%% %.1e  >1e-5: %3d | tail %4d finite, max rel %.1e; -inf in Stan only %d, in R only %d\n", g, k, sum(b), max(e[b]), quantile(e[b], .999), quantile(e[b], .99), sum(e[b] > 1e-5), sum(o), max(0, re[o]), sum(x$stan == -Inf & is.finite(x$r)), sum(is.finite(x$stan) & !is.finite(x$r)))) }

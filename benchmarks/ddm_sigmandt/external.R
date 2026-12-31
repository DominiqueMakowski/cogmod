# The R and Stan densities against reference values that are not ours: the
# tables of github.com/kiante-fernandez/ddm-starting-point-closed-form (MIT;
# read over the network, nothing saved). One compiled program, about 1 minute.
#
#   Rscript benchmarks/ddm_sigmandt/external.R <scratch directory>
S <- commandArgs(TRUE)[1]; B <- "https://raw.githubusercontent.com/kiante-fernandez/ddm-starting-point-closed-form/master/data/"
suppressMessages(pkgload::load_all(".", quiet = TRUE)); ns <- asNamespace("cogmod")
h <- read.csv(url(paste0(B, "highprec_grid.csv"))); tr <- read.csv(url(paste0(B, "tran_grid.csv"))); wf <- read.csv(url(paste0(B, "wienr_full.csv")))
mk <- function(g, t, v, a, w, sv, sw, st0, ref) data.frame(g, t, v, a, w, sv, sb = sw / (2 * pmin(w, 1 - w)), st0, ref = log(ref))
d <- rbind(with(h, mk("50-digit grid (extreme)", t, nu, a, (w1 + w2) / 2, eta, w2 - w1, 0, ref)), with(tr, mk("published priors (WienR)", t, v, a, w, sv, sw, 0, wienr)), with(wf, mk("7 parameters (WienR)", t - 0.3, v, a, w, sv, sw, st0, wienr)))
cat("cells", nrow(d), " dropped (range touches a boundary or density underflows):", sum(!(d$sb < 1 & is.finite(d$ref))), "\n"); d <- d[d$sb < 1 & is.finite(d$ref), ]
code <- paste0("functions {\n", cogmod_ddm_stanvars()[[1]]$scode, "}\ndata { int N; vector[N] t; vector[N] v; vector[N] a; vector[N] w; vector[N] sv; vector[N] sb; vector[N] st0; }
generated quantities { vector[N] ld; for (n in 1:N) ld[n] = cogmod_ddm_lpdf(t[n] | v[n], a[n], w[n], sv[n], sb[n], st0[n], 0, 0, 0); }")
f <- file.path(S, "ext.stan"); writeLines(code, f); m <- cmdstanr::cmdstan_model(f, dir = tempdir(), quiet = TRUE)
fit <- m$sample(c(list(N = nrow(d)), as.list(d[c("t", "v", "a", "w", "sv", "sb", "st0")])), fixed_param = TRUE, chains = 1, iter_sampling = 1, refresh = 0, sig_figs = 17, show_messages = FALSE)
d$stan <- as.numeric(fit$draws("ld", format = "draws_matrix")); d$r <- NA; i <- split(seq_len(nrow(d)), seq_len(nrow(d)) %/% 200)
for (k in i) d$r[k] <- ns$.ddm_ldens_var(with(d[k, ], list(t = t, drift = v, boundary = a, bias = w, response = 0 * t, sigmadrift = sv, sigmabias = sb, sigmandt = st0)))
for (g in unique(d$g)) { x <- d[d$g == g & d$ref > -12, ]; for (s in c("r", "stan")) { e <- abs(x[[s]] - x$ref); cat(sprintf("%-26s %-4s n %4d  median %.0e  99%% %.0e  max %.0e  > 1e-5: %d\n", g, s, nrow(x), median(e), quantile(e, .99), max(e), sum(e > 1e-5))) } }
x <- d[d$ref > -12, ]; x$err <- x$stan - x$ref; print(head(x[order(-abs(x$err)), c("g", "t", "v", "a", "w", "sv", "sb", "st0", "ref", "err")], 6), digits = 3, row.names = FALSE)
y <- x[abs(x$err) > 1e-5, ]; cat("failing cells: a * |v| range", signif(range(y$a * abs(y$v)), 2), " t/a^2 range", signif(range(y$t / y$a^2), 2), " sigmabias range", signif(range(y$sb), 2), "\n")

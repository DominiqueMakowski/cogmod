# Does the lower end of the sigmandt range have to know about the drift? R only.
# A: cutoff from the driftless exponent, as the package has it.
# B: cutoff from the exponent with drift, -(c/u) + |v| a wl - v^2 u / 2.
#
#   Rscript benchmarks/ddm_sigmandt/cutoff.R
suppressMessages(pkgload::load_all(".", quiet = TRUE)); ns <- asNamespace("cogmod")
gl <- ns$.gauss_legendre; lf <- ns$.ddm_lfpt; lae <- ns$.log_add_exp
rule <- function(d, N, dead, B) with(d, {
  z <- a * wl
  if (B) { D <- dead + pmax(1.5, pmax(z - abs(v) * t, 0)^2 / (2 * t)); cut <- 2 * z^2 / (sqrt(D) + sqrt(D + 2 * abs(v) * z))^2
  } else { cc <- z^2 / 2; cut <- cc / (pmax(1.5, cc / t) + dead) }
  full <- t - st0 > cut
  half <- ifelse(full, -log1p(-pmin(st0 / t, 1 - 1e-15)), log(t) - log(cut)) / 2
  q <- gl(N); out <- rep(-Inf, length(t))
  for (j in seq_len(N)) { h <- half * (q$nodes[j] - 1); out <- lae(out, log(q$weights[j]) + h + lf(t * exp(h), v, a, wl, sv)) }
  out + log(half * t / st0) })
set.seed(5); n <- 12000
d <- data.frame(t = exp(runif(n, log(.03), log(3))), v = rnorm(n, 0, 4), a = exp(rnorm(n, .4, .4)), wl = plogis(rnorm(n, 0, .8)), sv = abs(rnorm(n, 0, 1)) * rbinom(n, 1, .5), st0 = exp(rnorm(n, -2.3, .8)))
r <- rule(d, 160, 120, FALSE); r2 <- rule(d, 220, 160, TRUE)
ok <- is.finite(r) & r > -12
cat("reference check:", signif(max(abs(r - r2)[ok]), 2), "\n")
pk <- ns$.ddm_ldens_var(with(d, list(t = t, drift = v, boundary = a, bias = 1 - wl, response = 1 + 0 * t, sigmadrift = sv, sigmabias = 0 * t, sigmandt = st0)))
rl <- ns$.ddm_ldens_var(with(d, list(t = t, drift = -v, boundary = a, bias = 1 - wl, response = 1 + 0 * t, sigmadrift = sv, sigmabias = 0 * t, sigmandt = st0)))
r0 <- if (max(abs(pk - r)[ok]) < max(abs(rl - r)[ok])) pk else rl
b <- cut(abs(d$v) * d$a * d$wl, c(0, 2, 4, 6, 8, 12, 100))
f <- function(x) tapply(abs(x - r)[ok], b[ok], function(e) sprintf("%.0e/%.0e", max(e), quantile(e, .99)))
cat("columns: |v| a wl; max / 99% error\n")
out <- rbind(cells = table(b[ok]), `package R rule` = f(r0))
for (N in c(9, 11, 13, 15)) for (dd in c(12, 14, 16)) for (B in c(FALSE, TRUE)) out <- rbind(out, setNames(list(f(rule(d, N, dd, B))), 1)[[1]]) -> out
rownames(out)[-(1:2)] <- as.vector(t(outer(as.vector(t(outer(c(9, 11, 13, 15), c(12, 14, 16), paste))), c("A", "B"), paste)))
print(noquote(out))

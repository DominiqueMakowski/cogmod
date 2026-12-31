# How often WALNUTS cuts a trajectory short, with the ESS that goes with it.
#
#   mkdir walnutpie   # the headers in stanli's runtime/ext/walnutpie, v0.47.0
#   python instrument.py walnutpie/walnuts.hpp
#   g++ -std=c++20 -O2 -w -I. -I<Eigen> mech.cpp -o mech
#   Rscript mech.R ./mech
#
# <Eigen> is RcppEigen's include/ directory. About 15 seconds.
exe <- commandArgs(TRUE)[1]
N <- 20
seeds <- 8
run <- function(rho, max_error, scale) {
  f <- tempfile()
  on.exit(unlink(f))
  r <- as.numeric(strsplit(system2(exe, c(N, rho, max_error, scale, seeds, shQuote(f)), stdout = TRUE), " ")[[1]])
  x <- array(readBin(f, "double", N * 500 * 4 * seeds), c(N, 500, 4, seeds))
  ess <- vapply(seq_len(seeds), function(s) {
    min(apply(aperm(x[, , , s], c(2, 3, 1)), 3, posterior::ess_bulk))
  }, numeric(1))
  data.frame(rho = rho, max_error = max_error, macro_scale = scale, step = r[1], halved_pct = r[2],
             irreversible_pct = r[3], trajectories_cut_pct = r[4], macro_steps = r[5], grads_per_draw = r[6],
             min_ess = sprintf("%.0f [%.0f, %.0f]", stats::median(ess), min(ess), max(ess)))
}
out <- rbind(
  do.call(rbind, lapply(c(0, 0.5, 0.8, 0.95, 0.99), run, max_error = 0.5, scale = 1)),
  do.call(rbind, lapply(c(0.1, 0.25, 1, 2, 5), function(e) run(0.95, e, 1))),
  do.call(rbind, lapply(c(0.75, 0.5, 0.25), function(s) run(0.95, 0.5, s))))
print(out, digits = 3, row.names = FALSE)

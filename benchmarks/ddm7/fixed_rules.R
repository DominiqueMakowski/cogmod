# The rules cogmod had before the per-trial ones: 13 time nodes, 11 start
# points, or 11 x 15, at every trial. Kept as the reference the scripts here
# compare the package against; `fixed_range_stan()` is `.ddm_range_stan()` as it
# was, reading the internals it needs from `ns`.
#
#   source("benchmarks/ddm7/fixed_rules.R")
#   fixed_swap(code)    # a Stan program of the package, with these rules in

fixed_range_stan <- function(ns = asNamespace("cogmod")) {
  .ddm_range_quad <- ns$.ddm_range_quad
  .DDM_RANGE_NODES <- c(st0 = 13L, sw = 11L, both = 15L)
  .DDM_RANGE_DEAD <- 16
  .DDM_RANGE_SWITCH <- 0.35
  lit <- function(v) formatC(v, format = "g", digits = 15, width = 1)
  q_t <- .ddm_range_quad(.DDM_RANGE_NODES[["st0"]])
  q_w <- .ddm_range_quad(.DDM_RANGE_NODES[["sw"]])
  q_b <- .ddm_range_quad(.DDM_RANGE_NODES[["both"]])
  us <- .DDM_RANGE_SWITCH
  E <- exp(-pi^2 * us / 2)
  dead <- .DDM_RANGE_DEAD
  paste0(sprintf("
// The averages over a start-point range sw and a non-decision-time range st0,
// by Gauss-Legendre rules of fixed length over the density cogmod_wfpt_lpdf()
// computes. One rule gives the value and, through autodiff, every partial.
//
// Time nodes go over log decision time s, u = exp(s), up to s = log(t), as in
// .ddm_ldens_var() on the R side, whose comment says why. This is half the
// length of that range. It starts at t - st0, or later where the density is
// dead: where the exponent c / u, with c = z^2 / 2 and z the distance to the
// boundary, exceeds by %s its value at t or at the peak.
real cogmod_ddm_st0_half(real t, real z, real st0) {
  real c = square(z) / 2;
  if (t - st0 > 1e-15 * t
      && (t - st0) * (fmax(1.5 * t, c) + %s * t) > c * t) {
    // not a difference of logs, which cancels for a small st0
    return -0.5 * log1p(-st0 / t);
  }
  if (c > 1.5 * t) return 0.5 * log1p(%s * t / c);
  return 0.5 * (log(%s * t) - 2 * log(z));
}
", lit(dead), lit(dead), lit(dead), lit(2 * (1.5 + dead))), sprintf("
// st0 alone. The nodes are vectors and nothing branches per node, which is
// what keeps the trial loop within the size stanli will map (past it, a
// gradient costs 2 to 40 times more). So each node evaluates both series, the
// small-time one at min(u, us) and the large-time one at max(u, us), and their
// product over the value at the switch us is the density on either side of it.
// For the same reason no max() of a vector is differentiated: stanli has no
// adjoint for it inside a mapped loop.
real cogmod_ddm_st0_lpdf(real t, real a, real w, real v, real sv, real st0) {
  real a2 = square(a);
  real wl = 1 - w;
  real z = a * wl;
  if (t > 1e140 * a2 || t < 1e-140 * a2 || z <= 0) return negative_infinity();
  // A range this short is its midpoint, to rounding. The rule's weights carry
  // log(range / st0), whose partials would cancel as st0 vanishes.
  if (st0 < 1e-8 * t) return cogmod_wfpt_lpdf(t - st0 / 2 | a, w, v, sv);
  real h = cogmod_ddm_st0_half(t, z, st0);
  real th = pi() * (wl > 0.5 ? w : wl);
  real s1 = sin(th);
  real s2 = (wl > 0.5 ? -4 : 4) * s1 * cos(th);  // 2 sin(2 pi wl)
  real s3 = 3 * s1 * (3 - 4 * square(s1));       // 3 sin(3 pi wl)
  vector[%d] e = exp(h * %s);
  vector[%d] u = (t / a2) * e;
  vector[%d] r = 2 / fmin(u, %s);
  vector[%d] l = (0.5 * square(pi())) * fmax(u, %s);
  vector[%d] e1 = exp(-w * r);
  vector[%d] E = exp(-l);
  vector[%d] E3 = E .* E .* E;
  vector[%d] d = 1 + (square(sv) * t) * e;
  vector[%d] S = (wl + (wl - 2) * e1
       + exp(-(1 + wl) * r) .* (wl + 2 + (wl - 4) * (e1 .* e1 .* e1)))
    .* (s1 + E3 .* (s2 + s3 * (E3 .* E .* E))) .* e .* r .* sqrt(r ./ d);
  if (!(min(S) > 0)) return negative_infinity();
  return log_sum_exp(
           log(%s .* S)
           + (square(sv * z) + 2 * v * z - (square(v) * t) * e) ./ (2 * d)
           - (0.25 * square(wl)) * r - l)
         + log(h * t / st0) - 2 * log(a)
         - log(s1 + %s * s2 + %s * s3) + %s;
}
", q_t$n, q_t$x1_row, q_t$n, q_t$n, lit(us), q_t$n, lit(us), q_t$n, q_t$n,
  q_t$n, q_t$n, q_t$n, q_t$w, lit(E^3), lit(E^8),
  # at the switch: (r / 2)^1.5 for u^-1.5, and exp(pi^2 us / 2) from the
  # large-time series there, whose pi has cancelled
  lit(pi^2 * us / 2 - 0.5 * log(2 * pi) - 1.5 * log(2))), sprintf("
// The average over the start points wl (weights q) at one decision time, less
// 2 log(a). s1, s2 and s3 are k sin(k pi wl), read only past the switch.
real cogmod_ddm_sw_avg(real t, real a2, vector wl, vector z, real v, real s22,
                       vector q, vector s1, vector s2, vector s3) {
  if (t > 1e140 * a2 || t < 1e-140 * a2) return negative_infinity();
  real u = t / a2;
  real d = 1 + s22 * t;
  real k2 = s22 / (2 * d);
  real lc = -square(v) * t / (2 * d) - 0.5 * log(d);
  vector[%d] S;
  if (u < %s) {
    real r = 2 / u;
    vector[%d] e1 = exp((wl - 1) * r);
    S = wl + (wl - 2) .* e1
        + exp((-1 - wl) * r) .* (wl + 2 + (wl - 4) .* (e1 .* e1 .* e1));
    k2 -= 1 / (2 * t);
    lc -= 0.5 * log(2 * pi()) + 1.5 * log(u);
  } else {
    real l = square(pi()) * u / 2;
    S = s1 + exp(-3 * l) * s2 + exp(-8 * l) * s3;
    lc += log(pi()) - l;
  }
  if (!(min(S) > 0)) return negative_infinity();
  return log_sum_exp(log(q .* S) + k2 * square(z) + (v / d) * z) + lc;
}
", q_w$n, lit(us), q_w$n), sprintf("
// sw, alone or with st0. With both open the time nodes are shared by all the
// start points, and laid out for the one nearest the boundary.
real cogmod_ddm_sw_lpdf(real t, real a, real w, real v, real sv, real sw,
                        real st0) {
  real a2 = square(a);
  vector[%d] wl = (1 - w) + (0.5 * sw) * %s;
  vector[%d] z = a * wl;
  vector[%d] q = 0.5 * %s;
  if (z[1] <= 0) return negative_infinity();
  real s22 = square(sv);
  vector[%d] s1 = rep_vector(0, %d);
  vector[%d] s2 = s1;
  vector[%d] s3 = s1;
  if (t >= %s * a2) {
    s1 = sin(pi() * wl);
    s2 = 4 * (s1 .* cos(pi() * wl));
    s3 = 3 * (s1 .* (3 - 4 * square(s1)));
  }
  if (st0 < 1e-8 * t) {
    return cogmod_ddm_sw_avg(t - st0 / 2, a2, wl, z, v, s22, q, s1, s2, s3)
           - 2 * log(a);
  }
  real h = cogmod_ddm_st0_half(t, z[1], st0);
  array[%d] real lp = {
%s
  };
  // log_sum_exp() of nothing but -inf has a NaN gradient
  if (max(lp) == negative_infinity()) return negative_infinity();
  return log_sum_exp(lp) + log(h * t / st0) - 2 * log(a);
}
", q_w$n, q_w$x, q_w$n, q_w$n, q_w$w, q_w$n, q_w$n, q_w$n, q_w$n, lit(us),
  q_b$n, paste(sprintf(
    "    %s + h * %s + cogmod_ddm_sw_avg(t * exp(h * %s), a2, wl, z, v, s22, q, s1, s2, s3)",
    q_b$lw, q_b$x1, q_b$x1), collapse = ",\n")))
}

fixed_swap <- function(code, ns = asNamespace("cogmod")) {
  new <- ns$.ddm_range_stan()
  i <- regexpr(new, code, fixed = TRUE)
  stopifnot(i > 0)
  paste0(substr(code, 1, i - 1), fixed_range_stan(ns), substring(code, i + nchar(new)))
}

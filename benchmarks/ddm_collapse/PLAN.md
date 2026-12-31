# Plan 2: a `collapse` parameter for `cogmod_ddm()`

Written 2026-12-30 against 0.3.7 (dev, e76278d). Status: **not started**.
Plan 1, which it waited for, is done (`benchmarks/ddm_sigmandt/README.md`, then
`benchmarks/ddm7/README.md` for the per-trial nodes), and this plan was revised
the same evening to match the code it left. The order mattered because without
an affordable `sigmandt` this parameter mostly measures its absence.
When done, turn this file into the topic's `README.md` and delete the plan.
If it is dropped, record why in AGENTS.md under *Tried and decided against*.

## The idea

Both bounds move towards the midpoint at a constant rate. `collapse` (`g`) is
the share of the starting separation lost per second, so the separation is
`boundary * (1 - g t)`, and `collapse = 0` is today's model. The density is
**exact**, with no time steps and no quadrature.

With `a` the separation, `w` the bias, `b = a / 2`, `x0 = (w - 1/2) a`,
`c = 1 - g t`, and `D = +b c - x0` at the upper bound or `-b c - x0` at the lower:

```
log f(t) = L0(t / c) - 1.5 log(c) + g (b^2 c - x0^2) / 2
         + (sv^2 D^2 + 2 v D - v^2 t) / (2 (1 + sv^2 t)) - log(1 + sv^2 t) / 2
```

`L0` is the driftless density between *fixed* bounds, which the package already
has: `cogmod_wfpt0(t / (c a^2), ...) - 2 log(a)`. It holds because rescaling
space by `1 / c` and time to `t / c` turns converging lines into constant ones
and leaves Brownian motion as it was, up to the explicit factor. For `c <= 0`
the bounds have met and the density is 0.

## What is already measured

Scripts here, run from the repository root.

- **Correct.** `check.R`: within Monte Carlo error of 1e6 simulated trials,
  biased start included. R and Stan agree to 1e-13, and the Stan gradient
  matches central differences to 1e-9.
- **Cheap.** `cost.R`: 1.15-1.20x the DDM-4 per gradient, and 1.33-1.38x with
  `sigmadrift` (the DDM-5 alone is 1.10-1.13x).
- **Flexible enough.** Against two curved collapses (hyperbolic, late Weibull)
  the misfit fell from 41-51 log units per 1000 trials with fixed bounds to 3-6.
- **Estimable in principle.** From the information matrix, 500 trials of one
  participant give a standard error of 0.08-0.13 per second. It correlates
  0.75 with `boundary` and 0.3-0.4 with `sigmadrift`.
- **Easily confused with `sigmandt`.** `check.R`: data with *no* collapse and a
  0.1 s non-decision range are fitted with a collapse of 0.12-0.35 per second.
  `rivals.R`, on `rtdists::speed_acc`: collapse beat the DDM-4 clearly
  (more than 1.92 log units) for 15 of 17 participants under speed, but
  `sigmandt` beat collapse in all 34 cells. On top of all three
  variabilities, collapse still gained that much, with a positive rate, in 5
  of 17 speed cells and 9 of 17 accuracy cells (medians 0.7 and 2.2).
  Per-participant numbers in `rivals_results.md`.
- **`sigmandt` itself is recovered** when there is no collapse: 40 of 40
  intervals, no divergences (Plan 1). Step 1 asks whether that survives
  `collapse`.
- **The `sigmandt` nodes still work.** `nodes.R` (R only): with a collapse, the
  package's 7 or 13 nodes stay within 1e-5 on the log density until less than
  5% of the width is left, and about 5e-5 from there to the meeting point. The
  window has to end at `min(t, 1 / g)`: past the meeting point the error is
  2e-4 with that cap and 7e-3 without.

Published recovery is also reported as poor for collapsing bounds in general;
see Liu, Fengler, Frank & Harrison (arXiv 2503.18381) for the stage-wise method
that covers other shapes.

## Decisions for the user, before any code

- **D1. How is it switched off?** A dpar left out of `bf()` is *estimated*, so
  adding one changes every existing DDM call that does not write
  `collapse = 0`. (a) Accept that, as for the Wald's `sigmandt` and the
  LNR's `sigmabias`: a breaking change in `NEWS.md`, and a note from
  `cogmod_priors()`. (b) `cogmod_ddm(collapse = TRUE)` adds the dpar, and the
  default family is unchanged. **Recommended: (b).** The precedent is (a), but
  here the silent result would be a plausible number for an effect that may
  not exist. The cost is a registry entry that depends on an argument.
- **D2. Link.** `log`, like `sigmandt` (recommended: 0 stays the `bf()` value,
  though the link never reaches it), or `identity` with negative rates for
  widening bounds. The formula holds for those, but some trials then never
  respond and the density no longer sums to one.
- **D3. `sigmabias` next to `collapse`?** Recommended: not at first, with an
  error when both are estimated. The 7-parameter program is at 14,268 stanli
  instructions and 14,400 is the most known to pass, so there is no room for
  the extra terms, and `sigmabias` is close to unidentified in most designs
  (`benchmarks/ddm7/README.md`). This also favours (b) in D1: the collapse
  gets a Stan program of its own and the default one does not grow.

## Steps and gates

**Step 1 is a study, not a feature.** Fit it from a scratch copy of the
family; nothing goes into `R/` until it passes.

1. **Can it be told apart from `sigmandt`?** (Artemis.) 10 simulated data sets
   per cell, 20 participants x 200 trials: true `collapse` 0, 0.3 or 0.6 per
   second, true `sigmandt` 0 or 0.1 s, `sigmadrift` 0.5 throughout,
   `sigmabias` 0. Fit with `sigmandt` only, `collapse` only, and both; all with
   `sigmadrift` free. Then the same three on `speed_acc`, by condition.
   *Gates, on the model with both, pooled over the two `sigmandt` levels:*
   - true collapse 0: `loo` prefers the collapse model (difference above 2 SE)
     in at most 1 of the 20 data sets;
   - true collapse 0.3 or 0.6: 95% intervals cover it in at least 85%, and the
     average bias is under 0.1 per second;
   - Rhat of `collapse` and `sigmandt` below 1.01, and no more divergences than
     without it. Not every Rhat: in Plan 1, 28 of 40 fits had a population
     intercept or a between-participant SD above 1.01 after 500 draws.

   Reuse `benchmarks/ddm_sigmandt/hpc/`. The simulated part is 180 fits, about
   1,000 CPU hours, scaled from Plan 1's (6.9 CPU hours per `sigmandt` fit with
   the per-trial nodes). Order the cells by seed, so that a stopped array leaves
   the design balanced. **Show the user the design and the cost, and launch only
   on their yes.**

   **If the first two fail, stop,** write the result up and drop the feature.
2. **Implement.** Two Stan functions, and the same terms in `.ddm_lfpt()` and
   `.ddm_ldens_var()`:
   - without `sigmandt`, a collapsing version of `cogmod_wfpt_lpdf()`;
   - with it, a collapsing version of `cogmod_ddm_st0_rule<m>()`. Its nodes do
     **not** call a density function, they write the series out over vectors, so
     the collapse goes into those lines. At each node's decision time `t e`:
     `c = 1 - g t e`; the rescaled time `u` is divided by `c`; the distance to
     the bound `z` becomes `z - g t e a / 2` in the drift term only; and
     `- 1.5 log(c) + g (b^2 c - x0^2) / 2` joins the exponent. The Jacobian
     keeps `t e`, not the rescaled time. The window ends at `min(t, 1 / g)`,
     here and in `cogmod_ddm_st0_half()`.

   Keep to literal vector sizes, no early return per node, and no `max()` of a
   vector that gets differentiated (stanli; both READMEs say why). Then the
   registry entry, `cogmod_priors()`, `cogmod_inits()`, `.cogmod_checkdata()`.
3. **Simulation.** `rcogmod_ddm()` inverts a closed-form CDF that no longer
   applies. Invert the CDF numerically, on a grid in log time, vectorised over
   draws. `pcogmod_ddm()` integrates the density as it does for the
   variabilities, and `posterior_epred()` must not use the fixed-bound
   closed form.
4. **Check** the gradient, the cost and stanli as in Plan 1, with a
   `collapse` program in `.GP_VARIANTS`, with and without `sigmandt`. *Gate: no
   change to programs without it; at most 1.4x the same model without it, in
   both engines.* The 1.15-1.20x above is for the DDM-4 in CmdStan; with
   `sigmandt`, and on stanli, it is not measured. A refused loop shows as a cost
   many times higher (`benchmarks/ddm_sigmandt/engines.R`).
5. **Tests:** `collapse = 0` reproduces the current density exactly; the
   density sums to one; draws match the density; R equals Stan; an RT past the
   meeting point is finite with a finite gradient.
6. **Docs:** a `?cogmod_ddm` section, `NEWS.md`, and a line in `comparison.qmd`.
   Say plainly that `sigmandt` should be estimated alongside.

## Traps

- **The meeting point is a wall.** No response can come later than
  `ndt + sigmandt + 1 / g`, so one 5 s lapse holds the rate under about 0.2.
  The outlier component does not help: at 2 s its half-Normal is 10 SDs out.
  Start `g` well inside (at most a quarter of `1 / max(RT)`), have
  `.cogmod_checkdata()` warn about isolated slow responses, and count
  chains stuck against the wall in step 1.
- **Do not add a floor or a delay to the collapse.** Both need the stage-wise
  quadrature: 25-56x the DDM-4 for one switch (`cost.R`). If the switch *time* is
  estimated, the gradient is infinite at every RT that crosses it.
- **It is a DDM-only parameter.** With one bound per accumulator (RDM), a linear
  collapse is the same as adding a constant to both drifts.
- **It is not a conflict effect.** A distractor pushes evidence towards one
  response, early; a collapse pulls both bounds in, late. `Congruency` belongs
  on the drift and `bias`.
- Do not check against dRiftDM's default `kfe` solver: with moving bounds its
  density is off by a factor `1 / b(t)`. Its `im_zero` solver is right.

Leave all changes in the working tree. The user commits.

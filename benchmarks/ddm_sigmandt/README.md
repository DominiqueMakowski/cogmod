# `sigmandt` and `sigmabias` in `cogmod_ddm()`: averaging instead of `wiener_lpdf()`

Done 2026-12-30 (0.3.7), against 0.3.7 at e76278d. Windows 11 (i7-1265U),
CmdStan 2.38.0, stanli 0.26.0.

Until 0.3.6 an estimated `sigmabias` or `sigmandt` sent every trial to Stan's
7-parameter `wiener_lpdf()`: eight adaptive integrals per trial. The Stan code
now averages the package's own DDM-5 density over fixed Gauss-Legendre nodes,
as `.ddm_ldens_var()` does in R with more of them. One rule gives the value
and, through autodiff, every partial. `wiener_lpdf()`, its tolerance
(`.DDM_WIENER_PRECISION`), its offset (`.DDM_TAU0`) and the guard that kept it
out of its underflow (`cogmod_ddm_log_density_scale()`) are gone.

## Short answer

| | estimated | result |
| --- | --- | --- |
| agreement with R, log density above -12 | all | within 1e-5 on the plan's and the tests' grids (worst 5.8e-6) |
| gradient against central differences | all | worst 1.7e-7, no waiver |
| cost against the DDM-5 | `sigmandt` | 6.3x (was 70x) |
| | `sigmabias` | 3.9x (was 59x) |
| | both | 45x (was 256x) |
| cost against the old code | DDM-4, DDM-5 | 0.96, 0.99 |
| stanli against CmdStan | all five programs | 0.44-0.69 |
| fits, the article's data | `sigmandt` | no divergences, Rhat 1.005, 1.4x the DDM-5's leapfrog steps, elpd +83 (SE 15) |
| recovery, 40 data sets | `sigmandt` | 95% intervals cover the truth in all 40 |

Decided by the user on 2026-12-30, on these results:

- **`wiener_lpdf()` stays out of `cogmod_ddm()`.** One density everywhere, no waived
  gradient, no dependence on the version of Stan.
- **The decision-making article gains a third DDM** with `sigmadrift` and
  `sigmandt` free (DDM-6), next to the DDM-4 and DDM-5. Its reason for fixing
  `sigmandt`, that it is weakly identified, held for `sigmabias` only.
- `sigmandt` and `sigmabias` stay parameters of `cogmod_ddm()`, not a family of
  their own.

## The design

These are the fixed rules, as first written. Since then the package picks the
number of nodes per trial, with these as the largest rules, and changes series at
0.25 instead of 0.35: `benchmarks/ddm7/README.md`. The costs in this file are the
fixed rules'.

`.ddm_range_stan()` in `R/model_ddm.R` writes the Stan functions from
`.DDM_RANGE_NODES`, `.DDM_RANGE_DEAD` and `.DDM_RANGE_SWITCH`.
`benchmarks/ddm7/fixed_rules.R` keeps the version described here.

- **`sigmandt` alone:** 13 nodes over log decision time.
- **`sigmabias` alone:** 11 nodes over the start point.
- **Both:** 11 start points by 15 times, on one time grid shared by the start
  points.

The plan started from 11 time and 9 start nodes, with every node calling
`cogmod_wfpt_lpdf()`. Four things changed on the way.

1. **More nodes.** 11 time nodes were off by up to 3e-5 where the range reaches
   fast decisions next to a boundary (`bias` 0.1, `boundary` 0.5), and 9 start
   nodes by up to 5e-5. 13 and 11 hold 1e-5.
2. **No other time scale is better.** At small times the density is Gaussian in
   `sqrt(c / u)`, so nodes on `(c / u)^p` looked promising. Log time
   (`p -> 0`) had the smallest worst case at every node count from 9 up
   (`scale.R`).
3. **Vectors over nodes, not calls per node.** stanli maps a trial loop only up
   to a size (14,400 instructions passed, 45 calls of `cogmod_wfpt_lpdf()`, at
   about 350 each, did not), and unrolls everything inside it. The 143 calls
   that both ranges need were refused, and a gradient took about 2,300 ms where
   CmdStan took 55. In the vector form every node evaluates both series, at
   `min(u, us)` and `max(u, us)`, and their product over the value at the
   switch `us` is the density on either side: no branch per node. With the
   switch at 0.35 rather than 0.203, four small-time and three large-time terms
   keep 1e-9, which is all an average needs. The full program is now 9,300
   instructions.
4. **One time grid for all start points.** With both ranges open, the sines are
   then formed once per start point and the time terms once per time. It needs
   15 nodes rather than 13, since the range must suit the start point nearest
   the boundary (`shared_grid.R`).

The decision density is also called once per trial, with the lower boundary's
arguments flipped, where it was called once per boundary: stanli counts both.

**Do not differentiate `max()` of a vector here.** stanli has no adjoint for it
inside a mapped loop and falls back to recording the loop at every point
(2.9-3.8x CmdStan instead of 0.4-0.6x). `max()` in a comparison is fine.

## Accuracy

`agreement.R`, error of the log density where it is above -12, against
`.ddm_ldens_var()` at 40 nodes:

| cells | `sigmandt` | `sigmabias` | both |
| --- | ---: | ---: | ---: |
| the plan's grid | 2.5e-7 | 1.3e-6 | 2.0e-6 |
| the tests' grid | 2.6e-6 | 2.4e-7 | 5.8e-6 |
| 6,000 draws like the prior's | 5.8e-6 | 2.4e-5 | 8.3e-7 |

- The 2.4e-5 is one cell in 481: `sigmabias` 0.81 at a decision time of 24 ms.
- No value is `NaN` or `+Inf` in 31,464 cells, and none is `-Inf` where R is
  finite.
- **Far corners are not covered.** With 6,000 cells drawn over absurd ranges
  the error passes 1e-5 in 29% of those above -12, and can be tens of log
  units. With the separation in 0.3-5, `bias` in 0.02-0.98, `sigmabias` below
  0.9 and `sigmandt` below 1 s, the cells that fail have a decision time under
  45 ms together with `sigmabias` above 0.55 or `sigmadrift` above 18, except
  one with `bias` 0.04 and a range of 0.96 s (2.4e-5). The value there is smooth and its gradient is its
  own, so a sampler passes through; it just is not the exact density.
- The dead cutoff ignores the drift, as the R side's does. That costs 9e-5
  once `|drift| * boundary * w` passes 12 (`w` the relative distance to the
  boundary hit) and stays under 1e-5 below that. A cutoff that knows the drift
  removes it (`cutoff.R`); not worth its extra terms at such drifts.

`external.R` scores both densities against values that are not ours, from
[ddm-starting-point-closed-form](https://github.com/kiante-fernandez/ddm-starting-point-closed-form)
(largest error of the log density above -12):

| reference | cells | R | Stan |
| --- | ---: | ---: | ---: |
| 50-digit quadrature, extreme parameters, `sigmabias` | 645 | 1e-13 | 2e-4 |
| WienR, published priors, `sigmabias` | 1,781 | 1e-13 | 5e-6 |
| WienR, all 7 parameters | 301 | 1e-9 | 3e-7 |

The nine cells of the first row where Stan passes 1e-5 all have `sigmabias`
at 0.99 or more.

`gradient_check.R --families cogmod_ddm`, with `.GP_KNOWN` empty: 96 of 96
points over the five programs pass, worst relative error 4.2e-8 (all
estimated), 5.9e-8 (DDM-4), 1.7e-7 (DDM-5), 2.3e-8 (`sigmandt`) and 5.6e-8
(`sigmabias`). `engines.R` adds 400 points per program moved by N(0, 1.5) to
N(0, 6) on the unconstrained scale: every gradient is finite, in both engines.

## Cost

`benchmarks/wiener_stan/ladder.R --reps 21` (300 trials, one point), relative to
the DDM-5, median [min, max] within round:

| estimated | 0.3.6 | now |
| --- | ---: | ---: |
| none (DDM-4) | 0.86 | 0.93 [0.79, 1.12] |
| `sigmadrift`, `sigmandt` | 69.8 | 6.26 [5.61, 7.21] |
| `sigmadrift`, `sigmabias` | 59.0 | 3.87 [3.18, 4.81] |
| all three | 256 | 45.1 [40.7, 55.2] |

`gradient_cost.R --reps 21`, 5,000 trials: DDM-4 10.29 to 9.89 ms (0.96), DDM-5
11.35 to 11.23 ms (0.99).

`engines.R`, 1,000 trials, cycling over 20 points near the start:

| estimated | CmdStan | stanli | stanli / CmdStan |
| --- | ---: | ---: | ---: |
| none | 1.25 ms | 0.86 ms | 0.69 [0.66, 0.74] |
| `sigmadrift` | 1.43 ms | 0.93 ms | 0.67 [0.63, 0.71] |
| `sigmadrift`, `sigmandt` | 14.1 ms | 7.3 ms | 0.53 [0.47, 0.61] |
| `sigmadrift`, `sigmabias` | 9.6 ms | 5.9 ms | 0.63 [0.55, 0.71] |
| all three | 80 ms | 36 ms | 0.44 [0.42, 0.48] |

Here the multiples of the DDM-5 are 9.9, 6.7 and 56, above the ladder's: each
program was timed in a process of its own, at other points. `?cogmod_ddm`
quotes the per-trial rules' multiples, which are lower.

## Files

| file | what |
| --- | --- |
| `agreement.R` | R against Stan over 31,464 cells |
| `external.R` | R and Stan against an independent reference |
| `engines.R` | every program in CmdStan and stanli: loop mapping, agreement, finite gradients, cost |
| `scale.R`, `cutoff.R`, `shared_grid.R` | node placement, R only |
| `nodes.R`, `cost.R` | the first prototypes (one call per node), as the plan had them; `cost.R` also times `wiener_lpdf()` |
| `hpc/` | the fits below |

## A closed form for the start point

Fernandez (2026, [preprint](https://doi.org/10.2139/ssrn.7507587); code in the
repository above) integrates the DDM-5 density over the start-point range
exactly. The small-time series gives exponentials and normal distribution
functions, the large-time one the complex Faddeeva function. `sigmandt` still
needs quadrature there (48 nodes over the window).

- It could replace the 11 start-point nodes, never the time nodes. A model
  with `sigmandt` alone would not change.
- It would be exact at the wide start ranges where 11 nodes are not.
- Stan has no Faddeeva function, and stanli cannot load C++, so the large-time
  half would keep nodes or need a hand-written version. Differences of normal
  tails also need care as the range closes (their code falls back to five
  nodes below 0.01).

Tried later the same day in `benchmarks/ddm7/`: the large-time half does not
need the Faddeeva function, but stanli refuses the program. Choosing the number
of nodes per trial, also there, does better.

## Fits (step 5)

Run on Artemis on 2026-12-30 (job 12659660, 52 fits, about 430 core-hours),
default priors and inits, CmdStan. `hpc/`: `prep.R`, then `run.sh push`,
`smoke`, `submit`, `pull`, then `summarise.R`, which prints every number below.

**They ran the fixed rules, and hold for the per-trial ones.** The package
changed while they were running, so both versions of the program were evaluated
at the same 40 points around the posterior, on the article's data and on two of
the simulated data sets (4,000 trials, 70 parameters). The log density of a whole
data set differed by a constant that varied by less than 1e-4, and the gradient
by 2e-7 of its size. The per-trial version took 0.69-0.74x as long there.

### Does it sample? Yes

The decision-making article's data (4,620 trials) and formula, 4 seeds x 4 chains
x (500 warmup + 1,000). Gate: Rhat below 1.01, no more divergences than the
DDM-5, leapfrog steps per draw within 2x of it.

| | DDM-4 | DDM-5 | DDM-5 with `sigmandt ~ 1` |
| --- | ---: | ---: | ---: |
| leapfrog steps per draw | 12.0 | 17.2 | 23.5 (1.37x) |
| divergent transitions, 16 chains | 0 | 0 | 0 |
| largest Rhat | 1.003 | 1.003 | 1.005 |
| smallest bulk ESS, of 4,000 | 2,578 | 1,158 | 1,172 |
| elpd (loo) | 1218 | 1254 | 1337 |

- `sigmandt` is worth 82.9 (SE 14.9) in elpd over the DDM-5, and the four seeds
  agree to 0.2. It comes out at 0.129 s (95% interval 0.113-0.146), well away
  from its prior's median of 0.050.
- **It changes the article's ranking.** Against its cached models, on the same
  trials: ahead of the LNR by 20.5 (SE 8.9), which beats the DDM-5 by 63, and
  level with the LBA (7.8, SE 7.6). None of the race models has a `sigmandt`,
  so this is not a like-for-like comparison of the processes.
- The effect of Speed on the boundary keeps its direction (-0.66 to -0.75 on the
  link), and the one on drift stays unclear, as in the DDM-5. The bias goes from
  0.50 to 0.37 and `ndt` from 0.324 to 0.301 s, now a lower bound.
- On the one node that ran both models, a gradient cost 8.7x the DDM-5's and a
  whole chain 12x. With the per-trial rules that would be about 6.5x and 9x. Nodes
  differ by 3x in speed, so chain times compare only within one.

### Does it recover? Yes, for `sigmandt`

20 participants x 200 trials, random intercepts on `mu`, `boundary` and `ndt`,
`sigmabias` 0, 1% outliers, 4 chains x (500 + 500). The plan had 20 data sets per
row; the user stopped it at 10. Gate: 95% intervals cover the truth in at least
85% of data sets.

| true `sigmandt` | true `sigmadrift` | covered | median estimate | mean 95% interval | error of the posterior mean, log (SE) |
| ---: | ---: | ---: | ---: | --- | ---: |
| 0.05 s | 0 | 10 / 10 | 0.048 | 0.022-0.071 | -0.14 (0.09) |
| 0.05 s | 0.8 | 10 / 10 | 0.051 | 0.030-0.072 | -0.03 (0.08) |
| 0.15 s | 0 | 10 / 10 | 0.145 | 0.125-0.169 | -0.03 (0.02) |
| 0.15 s | 0.8 | 10 / 10 | 0.146 | 0.128-0.169 | -0.02 (0.02) |

- 40 of 40 puts the coverage above 91% (exact 95% bound). Ten per row is too few
  to judge a row by itself.
- **The `normal(-3, 1)` prior barely pulls.** Its median is 0.05 s, and the
  0.15 s rows come out 2-3% low, about one standard error. The 0.05 s rows sit at
  the prior's median, so they say less about it.
- True `sigmadrift` 0.8 is covered in 18 of 20, with a median of 0.74. A true 0
  cannot be reached on the link: the estimates are 0.19-0.42.
- No divergences in 40 fits. In 28 of them some Rhat passes 1.01 (worst 1.040),
  always a population intercept (`mu`, `boundary`, `ndt`) or a between-participant
  SD, never `sigmandt` (1.006 at most). 500 draws per chain are few for the
  intercepts of a multilevel model; a real analysis should take more.
- Leapfrog steps per draw: 35-76. The model that was fitted is the one that made
  the data, with `sigmabias` at 0. With both ranges real, see
  `benchmarks/ddm7/README.md`.

## For the `collapse` plan

`benchmarks/ddm_collapse/PLAN.md` expects each node to call a density function
that a collapsing one could replace. The nodes no longer do: the series, the
drift term and the Jacobian are written out over vectors in
`cogmod_ddm_st0_rule<m>()` and `cogmod_ddm_sw_avg<k>()`. A collapse would enter
there as a rescaled time `u` and two more terms in the exponent. stanli leaves
little room for them when both ranges are open: that program is at 14,268
instructions, and 14,400 is the most known to pass (`benchmarks/ddm7/README.md`).

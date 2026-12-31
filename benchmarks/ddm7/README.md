# The 7-parameter DDM: nodes chosen per trial, and which 6th parameter to free

Explored on 2026-12-30 on top of `benchmarks/ddm_sigmandt/`, and put into
`cogmod_ddm()` the same day (0.3.7): `.ddm_range_stan()` in `R/model_ddm.R`
writes the Stan functions from `.DDM_RANGE_NODES`, `.DDM_RANGE_H` and
`.DDM_RANGE_X`. Windows 11 (i7-1265U), CmdStan 2.38.0, stanli 0.26.0. "Fixed"
below is what it replaced: the most nodes at every trial, kept in
`fixed_rules.R`.

## Short answer

- **Cost.** Choosing the number of quadrature nodes per trial, instead of
  always using the most, makes the DDM-7 about 0.35x as expensive per gradient
  and the two 6-parameter models about 0.65x, at the same accuracy.
- **The closed form for `sigmabias` is not the way.** It works in CmdStan, but
  stanli refuses it and runs it 16-20x slower. The per-trial rules beat it
  anyway.
- **Comparing the two 6-parameter models is safe in one direction only.** It
  finds the right one when one range is real. When both are, `sigmabias` alone
  looks useless, and only the DDM-7 shows it.
- **It samples, but `sigmabias` can be close to unidentified.** One DDM-7 fit ran
  without a divergence. With one drift rate and `bias` free, 1,000 trials hardly
  tell a `sigmabias` of 0 from one of 0.9, so its prior decides, and `ndt` and
  `bias` move with it. Fixing `bias`, coding responses by stimulus, or varying
  the boundary gives about ten times the information. The recovery study bears
  it out on 180 fits: no divergence anywhere, a `sigmabias` of 0.6 recovered
  wherever something varies, one of 0.3 only weakly, and the default prior of
  the time pulling a large one down in 1,000 trials. It was widened for that.

| estimated, besides `sigmadrift` | CmdStan, ms: fixed / per trial | ratio | x DDM-5 | stanli, ms: fixed / per trial | ratio | x DDM-5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `sigmandt` | 16.9 / 10.6 | 0.63 | 7 | 7.8 / 5.2 | 0.66 | 5 |
| `sigmabias` | 8.8 / 5.8 | 0.66 | 4 | 5.5 / 4.7 | 0.86 | 4 |
| both (DDM-7) | 110 / 38 | 0.35 | 24 | 49 / 21 | 0.44 | 19 |

`engines.R`: the `brms` program on 1,000 trials simulated at drift 2, boundary
1.3, `sigmadrift` 0.6, `sigmabias` 0.3, `sigmandt` 0.12 s, at 20 points near the
truth. "x DDM-5" is the new cost over the DDM-5's (1.6 ms, 1.1 ms). Between runs
the CmdStan times moved by up to 30%, the ratios less. The gain depends on the
parameters: with a narrow start range and slow decisions it is larger, with
`sigmabias` near 0.6 and a wide `sigmandt` it is smaller.

Measured again once in the package, 1,000 trials at the check's own parameter
values: `gradient_cost.R --reps 21` against the fixed rules gives 0.27 for the
DDM-7 (98.6 to 27.0 ms) and 0.63 for both 6-parameter models.
`ddm_sigmandt/engines.R` puts `sigmandt`, `sigmabias` and both at 6.5, 3.4 and 15
times the DDM-5 in CmdStan, and 5.0, 3.7 and 13 times in stanli. `?cogmod_ddm`
quotes the two sets together (5 to 7, 3 to 4, 15 to 25). The DDM-5 read 1.11 there; repeated with 41 longer blocks, both ways
round, it is 1.03 and 0.99, so unchanged.

## Per-trial rules

The fixed rules averaged over 13 time nodes, 11 start nodes, or 11 x 15 when both
ranges are open, for every trial. Two numbers say how many a trial needs:

- `h`, half the length of the log-time range the nodes cover. Below 0.7, seven
  time nodes are within 2e-6 of sixty.
- `x`, the slope times half-width plus the curvature of the log density over
  the start range, at the time in the window where the density peaks. Below 1,
  five start nodes are within 1e-5 of the exact average, below 4 seven
  are within 2e-6 (`nodes.R 3`).

| open | rule |
| --- | --- |
| `sigmandt` | 7 if `h` < 0.7, else 13 |
| `sigmabias` | 5 if `x` < 1, else 11 |
| both | 5 x 7 if `x` < 1 and `h` < 0.7; 7 x 9 if `x` < 4 and `h` < 1.2; else 11 x 15 |

With both open that is 65 evaluations per trial on average over 18 plausible
settings (37 to 109), where the fixed rule always made 165 (`nodes.R 1`).

**What stanli dictates.** It maps a trial loop only up to a size, here 14,268
instructions with 14,400 known to pass. So: literal vector sizes (one Stan
function per rule, written by R), no early return inside the inner function
(each is expanded at every call), and 7 x 9 rather than 7 x 11 in the middle,
which was refused. The size does not depend on the formula: a model with
predictors and random effects on every parameter maps too. A future stanli
could still move the limit. After any edit to these functions, run
`engines.R <scratch> cogmod_ddm stanli`: a refusal shows as a cost many times
higher.

## Checks

- **Values** (`agreement.R`, 28,153 cells against `.ddm_ldens_var()`): every
  cell of the plan's, the tests' and the prior-like grids whose log density is
  above -12 is within 1e-5, except the one that already was not (2.4e-5). No
  `NaN`. In the absurd corners the error is the fixed rules'.
- **Gradient** (`gradient_check.R --families cogmod_ddm`): 96 of 96 points, worst
  1.7e-7 (the DDM-5, unchanged); 5.6e-8 with a range open. Over 400 points moved
  far from the data (`ddm_sigmandt/engines.R`), every gradient is finite in both
  engines, and they agree to 2e-10.
- **Tests**: `model_ddm` passes, the slow fitting test included.
- The log density steps by up to about 1e-5 where a trial changes rule.
- **A reference that shares no rule with either side** (`crosscheck.R`,
  2026-12-31): a composite rule over plain decision time, 15,500 cells, log
  density above -12. `.ddm_ldens_var()` is within 6e-11 of it everywhere. Stan
  is within 1.1e-5 on the 13,924 cells with the start point 5% or more of the
  separation from both boundaries and `sigmandt` at most 0.5 s (one cell above
  1e-5). Outside that, 13 of 548 cells are above 1e-5 and the worst is 7.8e-4:
  the largest rule runs short of nodes there. Along fine scans of `sigmandt`,
  `sigmabias` and the response time, a rule switch steps by 3.5e-7 at most.
  Below -12 the relative error is 4e-7 at the 99th percentile and 2.9e-4 at
  worst, again in those corners. It also found the R side wrong for a vanishing
  `sigmandt` (7e-5 at 1e-12 s, zero density below 1e-16 of the decision time),
  where Stan was right: fixed the same day, NEWS 0.3.7.

## A range estimated close to zero

Asked on 2026-12-31: would a prior concentrated on zero make a range that was
left out of `bf()` as good as fixed? Not in cost. `near_zero_cost.R`, stanli,
1,000 trials simulated without either range, the ranges held at the values
shown and the other parameters moved over 20 points; ms per gradient as a
multiple of the DDM-5's (1.0 to 1.2 ms):

| `sigmabias`, `sigmandt` held at | `sigmandt` estimated | `sigmabias` estimated | both |
| --- | ---: | ---: | ---: |
| 0.3, 0.12 s | 5.6 | 3.9 | 19.5 |
| 0.12, 0.05 s | 5.7 | 4.0 | 14.5 |
| 0.02, 0.005 s | 5.1 | 3.3 | 12.9 |
| 1e-3, 1e-4 s | 4.8 | 3.4 | 13.4 |
| 1e-6, 1e-7 s | 5.0 | 3.3 | 12.4 |
| 1e-9, 1e-12 s | 2.2 | 3.6 | 3.6 |

The cheapest rule still runs at every trial: 7 time nodes, 5 start points, 35
for both. Only a `sigmandt` below 1e-8 of the decision time takes the midpoint
instead, and `sigmabias` has no such cut. Two runs on a laptop, one of them
under load, agree to within about 15%; the table is the quiet one.

A `constant(0)` prior does make a left-out range free. brms then declares the
parameter in `transformed parameters` at 0, and the Stan code takes the path of
an exact zero. `constant_prior.R`, 600 simulated trials, 2 chains x (250 + 250),
`sigmabias` and `sigmandt` fixed in `bf()` against left out with that prior:
0.90 and 0.89 s per 1,000 leapfrog steps (0.94 and 0.93 in another run), the
same posterior to Monte Carlo error, and `log_lik()`, `posterior_predict()` and `loo()` work. `summary()`
lists the two at 0 with an Rhat of `NA`.

**Decided, 2026-12-31:** the default priors stay as they are. Having
`cogmod_priors()` return `constant(0)` for a variability parameter left out of
`bf()` would change what leaving one out means, so it is parked for a breaking
release, for every family at once (AGENTS.md, *Parked for a breaking release*).

## The closed form (Fernandez 2026)

[Preprint](https://doi.org/10.2139/ssrn.7507587),
[code](https://github.com/kiante-fernandez/ddm-starting-point-closed-form).
It needs the Faddeeva function only in the large-time half, and that half needs
no closed form: seven nodes give 2e-6 there. Below a rescaled time of 0.203,
three image terms with normal CDFs are exact to 2e-8 (`closed_form.R`).

Against the fixed rules in CmdStan it cost 0.55-0.80x with `sigmabias` alone and
0.56-0.61x with both ranges (`closed_form_cost.R`). stanli refused to map
either program: 16 ms per gradient against 1 ms. It is exact at the very wide
start ranges where nodes are not, which is the one reason to come back to it.

## Which 6th parameter?

`sixth_parameter.R`: maximum likelihood, outlier rate free. Gains are in log
units over the DDM-5.

**Real data** (words of `rtdists::speed_acc`, 34 participant x condition cells
of about 480 trials, `results/speed_acc.csv`), median and largest:

| | `sigmabias` | `sigmandt` | DDM-7 over `sigmandt` alone |
| --- | ---: | ---: | ---: |
| speed | 0.0, 0.4 | 29, 53 | 0.2, 2.7 |
| accuracy | 0.0, 1.1 | 9.8, 34 | 0.0, 0.9 |

`sigmandt` wins in all 34 cells (smallest gain 3.4).

**Simulated** (1,000 trials, `sigmadrift` 0.6, `sigmabias` 0.6 and / or
`sigmandt` 0.12 s, `results/simulated.csv`), median [range]:

| real | data sets | `sigmabias` | `sigmandt` | DDM-7 over the better one |
| --- | ---: | ---: | ---: | ---: |
| `sigmabias` | 5 | 7.5 [5.0, 10.9] | 0.0 | 0.0 [0.0, 3.1] |
| `sigmandt` | 4 | 0.1 [0.0, 0.2] | 13 [8.3, 22] | 0.0 [0.0, 0.3] |
| both | 8 | **0.1 [0.0, 0.2]** | 5.7 [1.2, 11] | 2.7 [0.6, 5.8] |

When both are real, `sigmabias` is hidden until `sigmandt` is freed, and even
then it is faint ("Fits" below). So a `sigmabias` model that gains nothing says little on its own. The
order that works: DDM-5, then both 6-parameter models, then the DDM-7 against
the better one. In `speed_acc` that last step gains next to nothing, so the
DDM-5 plus `sigmandt` is enough there. One set of true values, few data sets,
and one real experiment: enough to show the masking, not to give rates.

## Fits

`fit.R`, one simulated data set (seed 1: 1,000 trials at drift 2, boundary 1.3,
`sigmadrift` 0.6, `sigmabias` 0.6, `sigmandt` 0.12 s), 4 chains x (400 + 400),
default priors, CmdStan, both fits at once on a laptop:

| | DDM-7 | `sigmandt` only |
| --- | ---: | ---: |
| divergent transitions | 0 | 0 |
| largest Rhat | 1.006 | 1.005 |
| leapfrog steps per draw | 24 | 22 |
| wall time, compilation included | 27 min | 10 min |
| `sigmabias` (true 0.6) | 0.12 [0.02, 0.46] | fixed at 0 |
| `sigmandt` (true 0.12) | 0.09 [0.03, 0.16] | 0.09 [0.03, 0.16] |
| `ndt` (true 0.25) | 0.21 [0.19, 0.24] | 0.21 [0.19, 0.23] |
| `bias` (true 0.5) | 0.45 [0.41, 0.49] | 0.44 [0.41, 0.47] |

The sampler is fine; the estimate of `sigmabias` is its prior's (`normal(-2, 1)`
on the logit, the default then: 0.12 [0.02, 0.49]), and `ndt` and `bias` miss the truth with it.
`profile.R` shows why: log-likelihood without priors, `sigmabias` held, the rest
refitted.

| `sigmabias` held at | seed 1 | seed 2 | seed 3 | seed 4 | `ndt`, seed 1 | `bias`, seed 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.02 | -120.3 | -111.5 | -144.4 | -64.8 | 0.211 | 0.450 |
| 0.3 | -120.2 | -111.6 | -144.4 | -64.8 | 0.221 | 0.464 |
| 0.6 (true) | -120.0 | -110.9 | -144.6 | -64.6 | 0.245 | 0.500 |
| 0.9 | -120.7 | -110.4 | -145.0 | -66.7 | 0.263 | 0.531 |

The largest difference in a column is 2.2. Along it `ndt` moves by 50 ms and
`bias` by 0.08. So fixing `sigmabias = 0` when it is real biases those two by
about 35 ms and 0.05 here, and a DDM-7 with the default prior does the same. The
truth's own log-likelihood is the same in Stan and in `dcogmod_ddm()`, to three
decimals.

This is one drift rate per data set, which turns out to be the worst case.

## What an experiment can tell about `sigmabias`

`information.R`: 20,000 trials per design at the truth (boundary 1.3,
`sigmadrift` 0.6, `sigmabias` 0.6, `sigmandt` 0.12 s, `ndt` 0.25 s, `bias` 0.5),
the DDM-7's likelihood maximised with `sigmabias` free and at 0, and the gap
scaled to 1,000 trials in all. No priors.

| what varies | gain, `bias` free | gain, `bias` fixed at 0.5 |
| --- | ---: | ---: |
| nothing (one drift) | 0.3 | 3.3 |
| 2 drifts | 1.7 | 3.7 |
| 4 drifts | 3.0 | 5.0 |
| 2 stimuli (drift +/-), 1 drift | 3.7 | 3.4 |
| 2 stimuli, 2 drifts | 3.2 | 3.1 |
| 2 boundaries, 1 drift | 5.2 | 6.1 |
| 2 boundaries, 4 drifts | 5.9 | 6.8 |

With 4 drifts unless stated, changing the truth:

| truth | gain, `bias` free | gain, `bias` fixed at 0.5 |
| --- | ---: | ---: |
| `sigmabias` 0.3 | 0.1 | 0.0 |
| `sigmabias` 0.3, 2 boundaries as well | 0.2 | 0.2 |
| `sigmabias` 0.3, 2 stimuli and 1 drift | 0.2 | 0.2 |
| `sigmabias` 0.45, 2 boundaries as well | 1.2 | 1.4 |
| `sigmabias` 0.9 | 12.9 | 27.5 |
| `sigmandt` 0 (fixed there) | 6.9 | 8.9 |
| `sigmandt` 0.05 | 3.3 | 5.2 |
| `sigmandt` 0.2 | 2.4 | 3.9 |

- **A free `bias` is what hides `sigmabias`** when responses are coded as correct
  or error and all trials share a drift. Fixing `bias` at 0.5, which that coding
  implies when stimuli are balanced, or coding responses by stimulus so that
  the drift changes sign, brings back ten times the information.
- **A boundary that varies** (speed against accuracy) helps at least as much, with
  `bias` free. Difficulty levels help less.
- **A small range is nearly invisible.** At 0.3 the gain is 0.2 per 1,000 trials at
  best, so a gain of 3 takes about 15,000 trials.
- **Leaving it out costs little there**: at 0.3, `ndt` moves by 8 ms. At 0.6 it
  moves by 21 to 35 ms, and by up to 52 ms at 0.9.

One random data set per design, so a gain is good to about 0.2, and one truth
for the other parameters.

## The decision-making article's data

`article_data.R`: the 4,620 trials (335 errors) of the article, with its formula
plus `sigmabias`, so a drift and a boundary per condition and `bias` free. No
priors; log-likelihood relative to `sigmabias` 0, `sigmandt` free throughout.

| `sigmabias` held at | 0 | 0.1 | 0.2 | 0.3 | 0.45 | 0.6 | 0.8 | free (0.35) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| log-likelihood | 0 | 0.1 | 0.5 | 0.9 | 0.4 | -4.5 | -24.9 | 1.0 |

- **The article can leave it at 0.** Freeing it gains 1.0, `ndt` moves by 8 ms at
  the maximum, and `sigmandt` stays at 0.130 s.
- **Small and absent look alike there, large does not.** Nothing separates values
  from 0 to 0.45, which is where most of the default prior lies, so a DDM-7
  would mostly return that prior. But 0.6 and above are ruled out.
- **A real 0.6 would usually have shown.** In five data sets simulated from the
  fit with `sigmabias` 0.6 the gain is 8.5, 0.0, 3.7, 13.1 and 10.4. With 0.3 it
  is 1.2 and 2.3.

Seed 2 (gain 0) puts the truth 5.6 log units below the maximum, so the simulator
was checked against the density at these values (`bias` 0.59): over 66 data sets
the score at the truth is centred on 0 in all ten parameters, with the variance the
information predicts. That seed is an unlucky draw.

## Recovery study

All 180 fits, pulled on 2026-12-31.

`hpc/`: `prep.R`, `run.sh push`, `smoke`, `submit`, `pull`, then `summarise.R`,
which prints the gates, `priors.R` and `prior_search.R` for the prior, and
`check_default.R` for a fit under the default it led to. One
simulated data set per fit of the DDM-7, 4 chains x (500 + 500), CmdStan; 10 data
sets for each true `sigmabias` of 0, 0.3 and 0.6 in each row. The other true
values: `sigmadrift` 0.6, `sigmandt` 0.12 s, `ndt` 0.25 s, `bias` 0.5, 2% of
outliers.

| design | what varies | `bias` | trials | hours per fit |
| --- | --- | --- | --- | --- |
| `onedrift` | nothing: the case that fails | free | 1,000 | 0.4 (0.2 to 2.2) |
| `fixbias` | 4 difficulty levels | fixed at 0.5 | 1,000; 4,000 | 0.3; 1.3 (0.5 to 2.8) |
| `speedacc` | 2 difficulty levels x 2 boundaries | free | 1,000; 4,000 | 0.4; 1.3 (0.6 to 2.8) |
| `people` | `speedacc`, 20 participants x 200, random intercepts on drift, boundary and `ndt` | free | 4,000 | 4.5 (1.7 to 9.1) |

248 fit-hours on 4 cores each, where about 300 were expected.

Every fit used `normal(0, 1.5)` on the logit of `sigmabias`, close to uniform on
(0, 1). A narrower prior, the package's default included, comes from
reweighting the draws, so priors are compared on the same fits. The numbers
below are under the fits' own prior unless they say otherwise.

- **It samples.** No divergent transition, and none at the maximum tree depth, in
  180 fits. The Rhat of `sigmabias` is 1.018 at most (gate: 1.02) and that of any
  parameter 1.024; `sigmabias` has at least 307 effective draws of 2,000. A draw
  takes 20 or 21 leapfrog steps in `fixbias` and `speedacc`, 31 in `onedrift`,
  45 in `people`.
- **A `sigmabias` of 0.6 is informed wherever something varies.** Gate: the
  posterior SD of its logit below 0.7 of the prior's. Medians over the data sets:

  | design | trials | SD ratio | estimate | 95% interval | covers |
  | --- | ---: | ---: | ---: | --- | --- |
  | `onedrift` | 1,000 | 0.75 | 0.45 | 0.05 to 0.81 | 10 of 10 |
  | `fixbias` | 1,000 | 0.29 | 0.62 | 0.39 to 0.79 | 10 of 10 |
  | `speedacc` | 1,000 | 0.42 | 0.56 | 0.19 to 0.76 | 10 of 10 |
  | `fixbias` | 4,000 | 0.16 | 0.58 | 0.46 to 0.68 | 10 of 10 |
  | `speedacc` | 4,000 | 0.14 | 0.63 | 0.52 to 0.71 | 9 of 10 |
  | `people` | 4,000 | 0.15 | 0.65 | 0.55 to 0.75 | 9 of 10 |

  With one drift and `bias` free the data add little, as `information.R` said:
  fix `sigmabias` there.
- **A `sigmabias` of 0.3 is weakly informed.** The SD ratio is 0.56 to 0.76 with
  1,000 trials and 0.37 to 0.49 with 4,000. Estimates are 0.25 to 0.34 and the
  intervals cover in 9 or 10 of 10.
- **A true 0 is not taken for a large value.** None of the 60 intervals excludes
  0.2. The estimate, 0.13 to 0.28, is the prior's.
- **The other parameters are recovered.** The 95% intervals of `ndt`, `bias`,
  `sigmandt` and `sigmadrift` cover the truth in at least 90% of data sets in 63
  of 66 cells (gate: 85%). The other three are at 8 of 10, which chance gives
  over that many cells.
- **The default the package had, `normal(-2, 1)`, pulled a large `sigmabias`
  down in a short data set**, and `ndt` and `bias` with it: next section.

### The prior on `sigmabias`

`prior_search.R`: the same fits reweighted to 16 candidates, normal on the logit
and beta on the parameter. A data set left with fewer than 100 effective draws
is dropped, which is why the counts differ. With 4,000 trials the candidates
agree to within 3 ms on `ndt`. With 1,000 they do not. Each triple is for a true
`sigmabias` of 0, 0.3 and 0.6, as a mean over the data sets; the counts are over
the three.

`fixbias` and `speedacc`, 1,000 trials:

| prior on the logit | 2.5%, 50%, 97.5% | estimate | `ndt` error, ms | covers `sigmabias` | covers `ndt` |
| --- | --- | --- | --- | --- | --- |
| `normal(-2, 1)`, the default until 0.3.7 | 0.02, 0.12, 0.49 | 0.11, 0.15, 0.44 | 1, -4, -8 | 32 of 38 | 54 of 58 |
| `normal(-1.5, 1.5)`, the default since | 0.01, 0.18, 0.81 | 0.12, 0.20, 0.53 | 1, -2, -4 | 39 of 40 | 59 of 60 |
| `normal(-1, 1)` | 0.05, 0.27, 0.72 | 0.20, 0.26, 0.53 | 3, 0, -4 | 39 of 40 | 59 of 60 |
| `normal(-1, 1.5)` | 0.02, 0.27, 0.87 | 0.15, 0.24, 0.55 | 2, -1, -3 | 39 of 40 | 59 of 60 |
| `normal(0, 1.5)`, the fits' | 0.05, 0.50, 0.95 | 0.21, 0.30, 0.58 | 3, 1, -1 | 40 of 40 | 59 of 60 |

`onedrift`, 1,000 trials, where the estimate is mostly the prior:

| prior on the logit | estimate | `ndt` error, ms | covers `sigmabias` | covers `ndt` |
| --- | --- | --- | --- | --- |
| `normal(-2, 1)` | 0.11, 0.11, 0.13 | 3, -9, -32 | 9 of 16 | 18 of 24 |
| `normal(-1.5, 1.5)` | 0.14, 0.15, 0.19 | 5, -7, -26 | 19 of 20 | 24 of 28 |
| `normal(-1, 1)` | 0.25, 0.24, 0.28 | 8, -4, -23 | 19 of 20 | 25 of 29 |
| `normal(-1, 1.5)` | 0.29, 0.21, 0.27 | 12, -4, -23 | 20 of 20 | 28 of 30 |
| `normal(0, 1.5)` | 0.40, 0.35, 0.44 | 18, 3, -13 | 20 of 20 | 30 of 30 |

- **The old default is the narrowest of them, and it shows at a true 0.6.**
  It holds 2% of its mass above 0.5. Where the data inform `sigmabias` the
  estimate is 0.44 and `ndt` 8 ms low; where they do not, the estimate stays at
  0.13 and `ndt` is 32 ms low, with intervals that miss.
- **`normal(-1.5, 1.5)` widens upwards only.** It has the mass of `normal(-2, 1)`
  below 0.05 (17%) and 16% above 0.5. A true 0 is estimated where it was (0.12
  against 0.11, and 0.14 against 0.11 with one drift, `ndt` 2 ms further up
  there). A true 0.6 loses half its bias where the data inform it, and the
  intervals cover.
- **It does not rescue the design that cannot inform it.** With one drift and a
  true 0.6, `ndt` is still 26 ms low and its interval covers in 6 of 10 data
  sets, where the old default covered in 2. Over the 66 cells of the other
  parameters, coverage is under 85% in 5 with the new default, none below 6 of
  10, and in 6 with the old one, down to 2 of 10.
- **A higher centre buys little more at 0.6 and costs at 0.** With one drift,
  `normal(-1, 1.5)` returns 0.29 for a true 0 and moves `ndt` by 12 ms.
- **A wider prior at the same centre follows the data both ways.** At -1, an SD
  of 1.5 against 1 gives 0.15 against 0.20 at a true 0 and 0.55 against 0.53 at
  0.6, in the designs that inform it.
- **For a `sigmabias` left out of `bf()`, `beta(1, 3)` is the counterpart.** Its
  mean is that of `normal(-1.5, 1.5)`, 0.25, with 12% above 0.5. Reweighted, it
  gives 0.15, 0.23, 0.52 and `ndt` errors of 2, -1, -5 ms in the first table,
  and 0.17, 0.19, 0.22 and 5, -6, -25 in the second.
- **On the article's data the choice moves little.** The profile of
  `article_data.R` times each prior (the end of `prior_search.R`) gives a `sigmabias` of 0.16 [0.02, 0.42]
  under `normal(-2, 1)` and 0.21 [0.01, 0.47] under `normal(-1.5, 1.5)`; `ndt`
  moves by about 1 ms between them.

**Applied on 2026-12-31 (0.3.7):** `normal(-1.5, 1.5)` and `beta(1, 3)` are the
`link` and `nat` rows of the DDM's `sigmabias`, in place of `normal(-2, 1)` and
`beta(1, 5)`. The prior line is the only change to the Stan programs.
`gradient_check.R` passes on all five (96 points), and `gradient_cost.R
--reps 21` reads 1.02 for the DDM-7 and 1.01 with `sigmandt` fixed.

Reweighting says what a posterior would be, not how the sampler gets there. So
three cells of the study, seed 1 of each, were fitted again under the new
default, on a laptop (`fit_cell.R` with `ST_PRIOR=default`, then
`check_default.R`). Median and 95% interval, the fit against the study's fit
reweighted:

| cell | true | `sigmabias`, fitted | reweighted | `ndt`, fitted | reweighted | leapfrog steps per draw |
| --- | ---: | --- | --- | ---: | ---: | --- |
| `speedacc`, 1,000 | 0 | 0.12 [0.01, 0.42] | 0.11 [0.01, 0.42] | 0.249 | 0.249 | 17 (study: 17) |
| `speedacc`, 1,000 | 0.6 | 0.58 [0.17, 0.76] | 0.58 [0.04, 0.77] | 0.239 | 0.239 | 25 (20) |
| `onedrift`, 1,000 | 0.6 | 0.24 [0.02, 0.79] | 0.20 [0.01, 0.75] | 0.242 | 0.241 | 31 (37) |

No divergent transition, and an Rhat of 1.013 at most. The medians agree to
0.03 and `ndt` to 1 ms. The lower end of the interval at a true 0.6 does not
(0.17 against 0.04): a tail, on a few hundred effective draws either way.

## Files

| file | what |
| --- | --- |
| `fixed_rules.R` | the rules they replaced, as Stan text |
| `engines.R` | cost, agreement and loop mapping in CmdStan and stanli |
| `agreement.R` | values against the R reference |
| `crosscheck.R` | Stan and the R reference against a rule that shares nothing with either |
| `near_zero_cost.R` | what a range estimated close to zero costs |
| `constant_prior.R` | a range fixed through a `constant(0)` prior, against fixed in `bf()` |
| `fit.R` | one DDM-7 (or smaller) fit on simulated trials |
| `profile.R` | the likelihood over `sigmabias`, everything else refitted |
| `information.R` | what a design can tell about `sigmabias` |
| `article_data.R` | the same question for the decision-making article's data |
| `hpc/` | the recovery study |
| `nodes.R`, `tools.R` | how many nodes a trial needs, R only |
| `closed_form.R`, `closed_form_cost.R` | the exact start-point average |
| `sixth_parameter.R`, `results/` | the comparison above |

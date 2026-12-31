<!-- Draft for https://github.com/seantalts/stanli/issues/new - delete once posted -->

**Title:** `sample_walnuts()`: the default `max_error` cuts trajectories short on correlated posteriors

`sample_walnuts()` gives far fewer effective draws than `sample_model()` when parameters are correlated, even on a plain Gaussian. The cause seems to be the reversibility check, which ends many trajectories early at the default `max_error = 0.5`. Raising `max_error` recovers about half of the loss here.

### Example

stanli 0.47.0 (R-universe binary), R 4.5.3, Windows x64:

```r
library(stanli)
m <- stanli_model(code = "
  data { real rho; }
  parameters { vector[20] x; }
  model {
    x[1] ~ std_normal();
    for (i in 2:20) x[i] ~ normal(rho * x[i - 1], sqrt(1 - square(rho)));
  }", data = list(rho = 0.95))

min_ess <- function(f, ...) {
  ess <- sapply(1:8, function(seed) {
    fit <- f(m, seed = seed, warmup = 500, samples = 500, refresh = 0, ...)
    s <- posterior::summarise_draws(posterior::as_draws_array(fit), "ess_bulk")
    min(s$ess_bulk[s$variable != "lp__"])
  })
  sprintf("%.0f [%.0f, %.0f]", median(ess), min(ess), max(ess))
}
min_ess(sample_model)
for (e in c(0.1, 0.25, 0.5, 1, 2)) cat(e, min_ess(sample_walnuts, max_error = e), "\n")
```

Smallest bulk ESS of 2000 draws, median [min, max] over 8 seeds:

| sampler | min ESS |
| --- | --- |
| NUTS | 368 [291, 415] |
| WALNUTS, `max_error = 0.1` | 18 [8, 49] |
| WALNUTS, 0.25 | 28 [10, 49] |
| **WALNUTS, 0.5 (default)** | **78 [30, 120]** |
| WALNUTS, 1 | 202 [148, 277] |
| WALNUTS, 2 | 228 [149, 255] |

### What seems to happen

In `walnuts.hpp`, `macro_step()` halves the step until the energy error is within `max_error`, then returns `reversible(...)`. When that is `false`, the leaf fails, the doubling under construction is discarded, and `transition_w()` stops as if there had been a U-turn.

I added counters to a copy of the vendored headers and ran the same target (sampling phase only, 8 seeds):

| rho | `max_error` | macro steps failing the check | trajectories ended by it | min ESS |
| --- | --- | --- | --- | --- |
| 0 | 0.5 | 2.6% | 17% | 3009 |
| 0.8 | 0.5 | 2.9% | 33% | 311 |
| 0.95 | 0.5 | 3.0% | 44% | 74 |
| 0.99 | 0.5 | 3.2% | 50% | 20 |
| 0.95 | 0.1 | 8.7% | 72% | 11 |
| 0.95 | 1 | 0.3% | 5% | 175 |
| 0.95 | 2 | 0.0% | 0% | 203 |

The failure rate per macro step barely changes with correlation. But a correlated target needs longer trajectories, so more of them hit a failure before they turn. Keeping `max_error = 0.5` and shrinking the adapted macro step by a quarter has the same effect as raising `max_error`: 2% of trajectories cut, min ESS 187.

The same shows up on real models. On three multilevel decision models from [cogmod](https://github.com/DominiqueMakowski/cogmod) (brms programs, 53-65 parameters, 1000 observations, 4 x 500 draws, median over 3 seeds), the smallest bulk ESS over the population-level parameters is:

| model | NUTS | WALNUTS, 0.5 | WALNUTS, 2 |
| --- | --- | --- | --- |
| LNR | 493 | 68 | 206 |
| RDM | 430 | 53 | 226 |
| LBA | 606 | 19 | 99 |

R-hat reaches 1.42 at 0.5 and 1.04 at 2. At 2, WALNUTS is 2-4 times faster per draw, so it is roughly level with NUTS in ESS per second (my timings are rough).

### Suggestions

Both the rule and the 0.5 default are walnutpie's, and its current `main` (5710b033) gives nearly the same numbers, so the default itself may be a question for them. In stanli, these would help:

1. A note in `?sample_walnuts` that a low ESS can call for a *larger* `max_error`. The help page only says that smaller values take smaller steps where the posterior is hard, which suggests the opposite.
2. The share of trajectories ended by a failed macro step, as a sampler statistic. Nothing in the fit shows this at the moment.
3. Leapfrog or gradient counts, so that WALNUTS and NUTS can be compared without a clock.

WALNUTS does well where it should, and mostly keeps that at a larger `max_error`. Share of draws below y = -4 on Neal's funnel (10 dimensions, 4 x 5000 draws, median of 8 seeds; the truth is 9.1%): 8.7% at 0.5 and 6.8% at 2, against 0.5% for NUTS and 5.1% for NUTS at `delta = 0.99`.

I'm happy to share the counter code, or to repost this on walnutpie if you think it belongs there.

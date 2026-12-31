"""Add counters to walnutpie's walnuts.hpp, in place, without changing the sampler.

    python instrument.py walnutpie/walnuts.hpp

Counts macro steps, those that were halved, those that failed the
reversibility check, and the trajectories that a failed macro step ended.
Written against the copy vendored in stanli 0.47.0; an assertion fails if the
code it patches has moved.
"""
import sys

path = sys.argv[1]
src = open(path, encoding="utf-8").read().replace("\r\n", "\n")


def sub(old, new):
    global src
    assert src.count(old) == 1, (src.count(old), old)
    src = src.replace(old, new)


sub("template <Direction D, LogpGrad F, StepSizeAdapter A>\nstatic bool macro_step(",
    """struct Count {
  long macro = 0, halved = 0, irrev = 0, exhausted = 0, traj = 0, traj_cut = 0;
  bool failed = false;
};
inline Count g_count;

template <Direction D, LogpGrad F, StepSizeAdapter A>
static bool macro_step(""")
sub("""      return reversible(logp_grad, inv_mass, step, num_steps, min_micro_steps,
                        max_error, logp_next, theta_next, rho_next, grad_next);
    }
  }
  return false;""",
    """      const bool ok =
          reversible(logp_grad, inv_mass, step, num_steps, min_micro_steps,
                     max_error, logp_next, theta_next, rho_next, grad_next);
      g_count.macro++;
      if (num_steps != min_micro_steps) g_count.halved++;
      if (!ok) { g_count.irrev++; g_count.failed = true; }
      return ok;
    }
  }
  g_count.macro++; g_count.halved++; g_count.exhausted++; g_count.failed = true;
  return false;""")
sub("  for (depth = 1; depth <= max_depth; ++depth) {",
    "  g_count.failed = false; g_count.traj++;\n  for (depth = 1; depth <= max_depth; ++depth) {")
sub("  theta_grad = span_accum.grad_select_;",
    "  if (g_count.failed) g_count.traj_cut++;\n  theta_grad = span_accum.grad_select_;")
open(path, "w", encoding="utf-8", newline="\n").write(src)

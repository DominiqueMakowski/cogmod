// How often does WALNUTS cut a trajectory short? (README, "WALNUTS")
//
// walnutpie as vendored in stanli 0.47.0, with instrument.py's counters, on N
// normals in a chain correlated at rho: 4 chains x 500 warmup + 500 draws per
// seed. `scale` shrinks the macro step that warmup adapted. Prints the
// sampling-phase rates; writes the draws to a file, for the ESS in mech.R.
//
//   mech N rho max_error scale seeds draws.bin
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <random>
#include <vector>

#include "walnutpie/adaptive_walnuts.hpp"
#include "walnutpie/config.hpp"

using V = Eigen::VectorXd;
using Rng = std::mt19937_64;
static long n_grad = 0;

struct Target {
  double rho;
  void operator()(const V& x, double& lp, V& g) const {
    ++n_grad;
    const double v = 1 - rho * rho;
    g = V::Zero(x.size());
    lp = -0.5 * x(0) * x(0);
    g(0) = -x(0);
    for (int i = 1; i < x.size(); ++i) {
      const double r = x(i) - rho * x(i - 1);
      lp -= 0.5 * r * r / v;
      g(i) -= r / v;
      g(i - 1) += rho * r / v;
    }
  }
};

struct Handler {
  std::vector<V>* out;
  V last;
  void on_sample(const V& t, double) { out->push_back(t); }
  void on_warmup(const V& t, double, double, const V&) { last = t; }
  void on_warmup_complete(double, const V&) {}
  void on_logp_exception(const V&, const std::exception&) noexcept {}
};

int main(int argc, char** a) {
  if (argc != 7) return 1;
  const int N = atoi(a[1]), seeds = atoi(a[5]);
  const double rho = atof(a[2]), max_error = atof(a[3]), scale = atof(a[4]);
  FILE* f = fopen(a[6], "wb");
  if (!f) return 1;
  auto& k = walnutpie::detail::g_count;
  walnutpie::detail::Count tot;
  long grads = 0;
  double step = 0;
  // stanli's settings: tree depth 10, 5 halvings, walnutpie's own warmup.
  const auto sampling = walnutpie::SamplingConfigBuilder{}.min_max_iter(500, 500)
      .max_trajectory_doublings(10).max_step_halvings(5).max_hamiltonian_error(max_error).build();
  const auto warmup = walnutpie::WarmupConfigBuilder{}.min_max_iter(500, 500).build();
  for (int s = 1; s <= seeds; ++s) for (int chain = 1; chain <= 4; ++chain) {
    std::seed_seq seq{s, chain};
    Rng rng(seq);
    std::uniform_real_distribution<double> u(-2, 2);
    V x(N);
    for (int i = 0; i < N; ++i) x(i) = u(rng);
    std::vector<V> draws;
    Handler h{&draws, x};
    const Target target{rho};
    const walnutpie::InitChainConfig init(0.1, x, V::Ones(N));
    walnutpie::AdaptiveWalnuts<Target, Rng, Handler> adaptive(rng, h, target, init, warmup, sampling);
    for (int i = 0; i < 500; ++i) adaptive();
    walnutpie::WalnutsSampler<Target, Rng, Handler> sampler(
        rng, h, target, V(h.last), adaptive.inv_mass(), adaptive.step_size() * scale, 10, 5,
        adaptive.min_micro_steps(), max_error);
    k = {};
    n_grad = 0;
    for (int i = 0; i < 500; ++i) sampler();
    tot.macro += k.macro; tot.halved += k.halved; tot.irrev += k.irrev;
    tot.traj += k.traj; tot.traj_cut += k.traj_cut;
    grads += n_grad;
    step += adaptive.step_size() * scale;
    for (const auto& d : draws) fwrite(d.data(), sizeof(double), N, f);
  }
  fclose(f);
  printf("%g %g %g %g %g %g\n", step / (4 * seeds), 100.0 * tot.halved / tot.macro,
         100.0 * tot.irrev / tot.macro, 100.0 * tot.traj_cut / tot.traj,
         (double)tot.macro / tot.traj, (double)grads / tot.traj);
}

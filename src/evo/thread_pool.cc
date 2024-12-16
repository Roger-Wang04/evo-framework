#include "evo/thread_pool.hh"

#include <iostream>

#include "evo/gpm_config.hh"

namespace thread_pool {
thread_local rng::RNG thread_rng;
BS::thread_pool pool;

void init_thread_pool_and_rngs(std::size_t n_threads, std::size_t seed,
                               const Parameters &params) {
  std::vector<rng::RNG> rngs = rng::init_parallel_rngs(n_threads, seed);

  // Main thread RNG
  thread_rng = rngs[0];

  pool.reset(n_threads, [&params, rngs] {
    auto thread_idx = BS::this_thread::get_index();

    if (!thread_idx) {
      std::cerr << "Failed to get thread index, crashing\n";
      exit(-1);
    }

    // Child thread RNG
    thread_rng = rngs[1 + *thread_idx];

    // Phenotype-specific thread_local initialisation
    Phenotype::pre_run_thread(params);
  });
}
}  // namespace thread_pool

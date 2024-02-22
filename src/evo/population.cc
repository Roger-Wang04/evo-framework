#include "evo/population.hh"

thread_local rng::RNG thread_rng;

BS::thread_pool pool;

void init_thread_pool_and_rngs(std::size_t n_threads, std::size_t seed) {
  std::vector<rng::RNG> rngs = rng::init_parallel_rngs(n_threads, seed);

  // Main thread RNG
  thread_rng = rngs[0];

  pool.reset(n_threads, [rngs] {
    auto thread_idx = BS::this_thread::get_index();

    if (thread_idx == std::nullopt) {
      std::cerr << "Failed to get thread index, crashing\n";
      exit(-1);
    }

    // Child thread RNG
    thread_rng = rngs[1 + *thread_idx];
  });
}

#include "evo/rng.hh"

#include <chrono>
#include <loguru.hpp>

namespace rng {
thread_local std::uniform_real_distribution<double> uniform(0.0, 1.0);

[[nodiscard]] std::uint64_t get_user_seed_or_use_unix_time(
    std::optional<std::uint64_t> user_seed) {
  if (user_seed.has_value()) {
    return *user_seed;
  }

  LOG_F(INFO, "No user seed provided, generating seed based on current time");

  std::uint64_t time_seed =
      std::chrono::high_resolution_clock::now().time_since_epoch().count();

  return time_seed;
}

[[nodiscard]] RNG init_seeded_rng(std::uint64_t seed) { return RNG(seed); }

[[nodiscard]] std::vector<RNG> init_parallel_rngs(std::size_t n_threads,
                                                  std::uint64_t seed) {
  // First RNG without jump
  RNG rng(seed);

  std::vector<RNG> rngs = {rng};

  // Other n_threads RNGs jump 2^192 calls from the previous rng. Note that we
  // initialize n_threads + 1 RNGs, one for the main thread and one for each
  // child thread.
  for (std::size_t i = 1; i < n_threads + 1; i++) {
    RNG rng_i = rngs[i - 1];
    rng_i.long_jump();
    rngs.push_back(rng_i);
  }

  return rngs;
}
}  // namespace rng

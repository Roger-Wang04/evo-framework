#include "rng.hpp"

namespace rng {
std::uniform_real_distribution<double> uniform(0.0, 1.0);

RNG init_seeded_rng(std::uint64_t seed) {
  return RNG(seed);
}
}

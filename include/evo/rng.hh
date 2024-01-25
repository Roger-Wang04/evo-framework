#pragma once

#include <cstdint>
#include <random>

namespace rng {
using RNG = std::mt19937;

extern std::uniform_real_distribution<double> uniform;

RNG init_seeded_rng(std::uint64_t seed);
}

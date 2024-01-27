#pragma once

#include <cstdint>
#include <random>
#include <thirdparty/XoshiroCpp.hh>

namespace rng {
using RNG = XoshiroCpp::Xoshiro128PlusPlus;

extern std::uniform_real_distribution<double> uniform;

RNG init_seeded_rng(std::uint64_t seed);
std::vector<RNG> init_parallel_rngs(std::size_t n_threads, std::uint64_t seed);
}

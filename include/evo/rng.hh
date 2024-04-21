#pragma once

#include <cstdint>
#include <optional>
#include <random>
#include <thirdparty/Xoshiro256PlusPlusSIMD.hh>

namespace rng {
using RNG = Xoshiro256PlusPlusSIMD;

extern std::uniform_real_distribution<double> uniform;

std::uint64_t get_user_seed_or_use_unix_time(
    std::optional<std::uint64_t> user_seed);
RNG init_seeded_rng(std::uint64_t seed);
std::vector<RNG> init_parallel_rngs(std::size_t n_threads, std::uint64_t seed);
}  // namespace rng

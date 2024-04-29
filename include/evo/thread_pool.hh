#pragma once

#include "evo/parameters.hh"
#include "evo/rng.hh"
#include "thirdparty/BS_thread_pool.hpp"

namespace thread_pool {
extern thread_local rng::RNG thread_rng;
extern BS::thread_pool pool;

void init_thread_pool_and_rngs(std::size_t n_threads, std::size_t seed,
                               const Parameters &params);
}  // namespace thread_pool

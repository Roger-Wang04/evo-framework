#pragma once

#include "evo/gpm.hh"
#include "evo/population.hh"
#include "evo/rng.hh"
#include "thirdparty/BS_thread_pool.hpp"
#include <iostream>

thread_local rng::RNG thread_rng;

template<class G, class P> requires gpm::GPM<G, P>
Population<G, P>::Population(const Parameters &params, std::size_t n_threads, std::size_t seed) {
  this->generation = 0;
  this->agents.reserve(params.pop_size);
  this->new_agents.reserve(params.pop_size);
  this->largest_id = (std::int64_t)params.pop_size;

  this->init_thread_pool_and_rngs(n_threads, seed);
}

template<class G, class P> requires gpm::GPM<G, P>
void Population<G, P>::init_thread_pool_and_rngs(std::size_t n_threads, std::size_t seed) {
  std::vector<rng::RNG> rngs = rng::init_parallel_rngs(n_threads, seed);

  // Main thread RNG
  thread_rng = rngs[0];

  this->pool.reset(n_threads, [rngs] {
    auto thread_idx = BS::this_thread::get_index();

    if (thread_idx == std::nullopt) {
      std::cerr << "Failed to get thread index, crashing\n";
      exit(-1);
    }

    // Child thread RNG
    thread_rng = rngs[1 + *thread_idx];
  });
}

template<class G, class P> requires gpm::GPM<G, P>
void Population<G, P>::init_random_population(const Parameters &params) {
  for (std::size_t i = 0; i < params.pop_size; i++) {
    Agent<G, P> random_agent(i, params, thread_rng);
    this->agents.push_back(random_agent);
  }
}

template<class G, class P> requires gpm::GPM<G, P>
Aggregate<double> Population<G, P>::evaluate_agents_parallel(const Parameters &params) {
  BS::multi_future<double> futures = this->pool.submit_sequence(std::size_t{0}, this->agents.size(), [&](const unsigned long i) {
    Agent<G, P> &agent = this->agents[i];

    agent.phenotype.from_genotype(agent.genotype, params, thread_rng);
    agent.phenotype.determine_fitness(params);
    agent.fitness = agent.phenotype.fitness;

    return agent.fitness;
  });
  std::vector<double> fitness_data = futures.get();

  return Aggregate(fitness_data);
}

#pragma once

#include "evo/agent.hh"
#include "evo/aggregate.hh"
#include "evo/serializer.hh"

#include <map>
#include <thirdparty/BS_thread_pool.hpp>

template<class G, class P>
requires gpm::GPM<G, P>
class Population {
public:
  std::size_t generation;
  std::vector<Agent<G, P>> new_agents;
  std::vector<Agent<G, P>> agents;
  std::map<std::size_t, std::size_t> ancestors;

  std::int64_t largest_id;

  Population() {}
  Population(const Parameters &params, std::size_t n_threads, std::size_t seed);

  void init_random_population(const Parameters &params);
  Aggregate<double> evaluate_agents_parallel(const Parameters &params);
  void selection(const Parameters &params);
  void mutate(const Parameters &params);
  void next_generation();
  void persist_ancestry(Serializer &serializer, std::size_t generation_of_ancestry);
  void update_ancestry();
};

void init_thread_pool_and_rngs(std::size_t n_threads, std::size_t seed);

#include "population.ipp"

#pragma once

#include <thirdparty/BS_thread_pool.hpp>

#include "evo/agent.hh"
#include "evo/aggregate.hh"

template <class G, class P>
  requires gpm::GPM<G, P>
class Population {
 public:
  std::size_t generation{0};
  std::vector<Agent<G, P>> new_agents;
  std::vector<Agent<G, P>> agents;

  std::int64_t largest_id{-1};

  Population() {}
  Population(const Parameters &params, std::size_t n_threads, std::size_t seed);

  void init_random_population(const Parameters &params);
  Aggregate<double> evaluate_agents_parallel(const Parameters &params);
  void selection(const Parameters &params);
  void selection_single_objective(const Parameters &params);
  void selection_multi_objective(const Parameters &params);
  void selection_multi_objective_avg(const Parameters &params);
  void selection_multi_objective_pareto(const Parameters &params);
  void roulette_wheel_selection(const Parameters &params,
                                const std::vector<double> &agent_fitnesses);

  void linear_rank_selection(const Parameters &params,
                             const std::vector<double> &agent_fitnesses);
  void mutate(const Parameters &params);
  void next_generation();
  void update_ancestry();
};

#include "population.ipp"

#pragma once

#include "evo/gpm.hh"
#include "evo/population.hh"
#include "evo/thread_pool.hh"

template <class G, class P>
  requires gpm::GPM<G, P>
Population<G, P>::Population(const Parameters &params, std::size_t n_threads,
                             std::size_t seed)
    : generation(0), largest_id(params.pop_size) {
  this->agents.reserve(params.pop_size);
  this->new_agents.reserve(params.pop_size);

  thread_pool::init_thread_pool_and_rngs(n_threads, seed, params);

  if constexpr (gpm::MultiObjectivePhenotype<P, G>) {
    LOG_S(INFO) << "!!!! Using multi objective phenotype";
  }

#ifdef MULTI_OBJECTIVE_AVG_SELECTION
  LOG_S(INFO) << "!!!! Using multi objective average selection (no Pareto!)";
#endif
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::init_random_population(const Parameters &params) {
  for (std::size_t i = 0; i < params.pop_size; i++) {
    this->agents.emplace_back(i, params, thread_pool::thread_rng);
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
Aggregate<double> Population<G, P>::evaluate_agents_parallel(
    const Parameters &params) {
  BS::multi_future<double> futures = thread_pool::pool.submit_sequence(
      std::size_t{0}, params.pop_size, [&](const std::size_t i) {
        Agent<G, P> &agent = this->agents[i];

        agent.phenotype = P(agent.genotype, params, thread_pool::thread_rng);
        agent.phenotype.determine_fitness(params, thread_pool::thread_rng);

        if constexpr (gpm::SingleObjectivePhenotype<P, G>) {
          if (agent.phenotype.fitness <= 0.0) [[unlikely]] {
            LOG_S(ERROR) << "got bad fitness " << agent.phenotype.fitness;
            exit(1);
          }

          return agent.phenotype.fitness;
        } else if constexpr (gpm::MultiObjectivePhenotype<P, G>) {
          for (std::size_t j = 0; j < P::N_OBJECTIVES; j++) {
            if (agent.phenotype.fitness[j] <= 0.0) [[unlikely]] {
              LOG_S(ERROR) << "got bad fitness " << agent.phenotype.fitness[j]
                           << " (fitness " << j << ")";
              exit(1);
            }
          }

          // In the multi-objective phenotype case, report the scalarised fitness
          return gpm::avg_multiobjective_fitness<P, G>(agent.phenotype);
        } else {
          // unreachable: gpm::GPM requires P, G to be either SingleObjectivePhenotype
          // or MultiObjectivePhenotype
        }
      });
  std::vector<double> fitness_data = futures.get();

  return Aggregate(fitness_data);
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::selection(const Parameters &params) {
  if constexpr (gpm::SingleObjectivePhenotype<P, G>) {
    this->selection_single_objective(params);
  } else if constexpr (gpm::MultiObjectivePhenotype<P, G>) {
    this->selection_multi_objective(params);
  } else {
    // unreachable: gpm::GPM requires P, G to be either SingleObjectivePhenotype
    // or MultiObjectivePhenotype
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::selection_single_objective(const Parameters &params) {
  std::vector<double> agent_fitnesses;
  agent_fitnesses.reserve(this->agents.size());

  std::transform(
    this->agents.cbegin(), this->agents.cend(),
    std::back_inserter(agent_fitnesses),
    [](const auto &agent) { return agent.phenotype.fitness; }
  );

  this->roulette_wheel_selection(params, agent_fitnesses);
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::selection_multi_objective(const Parameters &params) {
#ifdef MULTI_OBJECTIVE_AVG_SELECTION
  this->selection_multi_objective_avg(params);
#else
  this->selection_multi_objective_pareto(params);
#endif
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::selection_multi_objective_avg(const Parameters &params) {
  // First, average the fitnesses of all objectives
  std::vector<double> averaged_fitnesses;
  averaged_fitnesses.reserve(this->agents.size());

  std::transform(
    this->agents.cbegin(), this->agents.cend(),
    std::back_inserter(averaged_fitnesses),
    [](const auto &agent) {
      return gpm::avg_multiobjective_fitness<P, G>(agent.phenotype);
    }
  );

  this->roulette_wheel_selection(params, averaged_fitnesses);
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::selection_multi_objective_pareto(const Parameters &params) {
  // Use maximin fitness (Balling, R. J., and S. A. Wilsonm 2001)
  std::vector<double> maximin_fitnesses;
  maximin_fitnesses.reserve(this->agents.size());

  constexpr double MAX_POSSIBLE_FITNESS = 100.0;

  for (std::size_t i = 0; i < this->agents.size(); i++) {
    const auto &agent_i = this->agents[i];
    double max_diff = std::numeric_limits<double>::lowest();

    for (std::size_t j = 0; j < this->agents.size(); j++) {
      if (j == i) {
        continue;
      }

      const auto &agent_j = this->agents[j];

      std::vector<double> differences(P::N_OBJECTIVES);

      // Get the differences of all objectives between agent i and j
      std::transform(agent_i.phenotype.fitness.cbegin(),
                     agent_i.phenotype.fitness.cend(),
                     agent_j.phenotype.fitness.cbegin(),
                     differences.begin(),
                     [](double fitness_i, double fitness_j) {
                       return fitness_j - fitness_i;
                     });

      double dom_diff = *std::min_element(differences.begin(), differences.end());
      if (dom_diff > max_diff) {
        max_diff = dom_diff;
      }
    }

    double maximin_fitness = (MAX_POSSIBLE_FITNESS - max_diff) / 2.0;
    double hybrid_fitness =
        maximin_fitness * gpm::avg_multiobjective_fitness<P, G>(agent_i.phenotype) / MAX_POSSIBLE_FITNESS;
    maximin_fitnesses.push_back(hybrid_fitness);

    // alpha is the weight of pareto optimality
    // constexpr double alpha = 0.5;
    // double hybrid_fitness = alpha * maximin_fitness + (1 - alpha) * avg_obj_fit;
    //
    // maximin_fitnesses.push_back(hybrid_fitness);
  }

  this->roulette_wheel_selection(params, maximin_fitnesses);
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::roulette_wheel_selection(const Parameters &params,
                                                const std::vector<double> &agent_fitnesses) {
  const double sum_fitness =
      std::accumulate(agent_fitnesses.cbegin(), agent_fitnesses.cend(), 0.0);

  // Proportional selection
  for (std::size_t i = 0; i < params.pop_size; i++) {
    const double r = rng::uniform(thread_pool::thread_rng) * sum_fitness;
    double cumulative_fit = 0.0;

    for (std::size_t agent_i = 0; agent_i < this->agents.size(); agent_i++) {
      const auto &agent = this->agents[agent_i];
      cumulative_fit += agent_fitnesses[agent_i];

      if (cumulative_fit >= r) {
        this->new_agents.emplace_back(this->largest_id, agent);
        this->largest_id += 1;

        break;
      }
    }
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::linear_rank_selection(const Parameters &params,
                                             const std::vector<double> &agent_fitnesses) {
  constexpr double sp = 1.5;
  const std::size_t n = params.pop_size;

  std::vector<std::size_t> idx(agent_fitnesses.size());
  iota(idx.begin(), idx.end(), 0);

  std::sort(idx.begin(), idx.end(),
            [&](std::size_t i, std::size_t j) {
              return agent_fitnesses[i] > agent_fitnesses[j];
            });

  // Now that we sorted the agents, we create create an agent id -> rank map
  // so that we can easily look up an agent's rank (and thus its probability of
  // selection)
  std::unordered_map<std::int64_t, std::size_t> agent_id_rank_map;
  for (std::size_t i = 0; i < n; i++) {
    const std::size_t agent_idx = idx[i];
    const auto &agent = this->agents[agent_idx];
    const std::size_t agent_rank = i;

    agent_id_rank_map[agent.id] = agent_rank;
  }

  // Calculate the probabilities for each rank
  std::vector<double> rank_probabilities(n, 0.0);
  for (std::size_t i = 0; i < n; i++) {
    std::size_t rank = i + 1;
    rank_probabilities[i] = (sp - (2 * sp - 2) * (rank - 1) / (n - 1)) / n;
  }

  // And finally, select using the rank probabilities
  for (std::size_t i = 0; i < n; i++) {
    const double r = rng::uniform(thread_pool::thread_rng);
    double cum_prob = 0.0;

    for (const auto &agent : this->agents) {
      const std::size_t agent_rank_idx = agent_id_rank_map[agent.id];
      const double agent_prob = rank_probabilities[agent_rank_idx];
      cum_prob += agent_prob;

      if (r < cum_prob) {
        this->new_agents.emplace_back(this->largest_id, agent);
        this->largest_id += 1;

        break;
      }
    }
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::mutate(const Parameters &params) {
  for (Agent<G, P> &new_agent : this->new_agents) {
    thread_pool::pool.detach_task([&new_agent, &params] {
      new_agent.genotype.mutate(params, thread_pool::thread_rng);
    });
  }

  thread_pool::pool.wait();
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::next_generation() {
  // Move mutated population into new population
  this->agents = std::move(this->new_agents);
  this->new_agents.reserve(this->agents.size());
  this->generation += 1;
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::update_ancestry() {
  for (auto &agent : this->agents) {
    agent.ancestor = agent.id;
    agent.genotype.ancestry_callback();
  }
}

// Serialization functions
template <class G, class P>
  requires gpm::GPM<G, P>
void to_json(json &j, const Population<G, P> &pop) {
  j = json{
    {"generation", pop.generation},
    {"agents", pop.agents},
    {"largest_id", pop.largest_id}
  };
}

template <class G, class P>
  requires gpm::GPM<G, P>
void from_json(const json &j, Population<G, P> &pop) {
  j.at("generation").get_to(pop.generation);
  j.at("agents").get_to(pop.agents);
  j.at("largest_id").get_to(pop.largest_id);
}

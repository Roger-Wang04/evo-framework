#pragma once

#include <iostream>
#include <iterator>

#include "evo/gpm.hh"
#include "evo/population.hh"
#include "evo/rng.hh"
#include "evo/thread_pool.hh"

template <class G, class P>
  requires gpm::GPM<G, P>
Population<G, P>::Population(const Parameters &params, std::size_t n_threads,
                             std::size_t seed)
    : generation(0), largest_id(params.pop_size) {
  this->agents.reserve(params.pop_size);
  this->new_agents.reserve(params.pop_size);

  thread_pool::init_thread_pool_and_rngs(n_threads, seed, params);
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

        if (agent.phenotype.fitness <= 0.0) [[unlikely]] {
          LOG_S(ERROR) << "got bad fitness " << agent.phenotype.fitness;
          exit(1);
        }

        return agent.phenotype.fitness;
      });
  std::vector<double> fitness_data = futures.get();

  return Aggregate(fitness_data);
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::selection(const Parameters &params) {
  this->roulette_wheel_selection(params);
  // this->linear_rank_selection(params);
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::roulette_wheel_selection(const Parameters &params) {
  const double sum_fitness =
      std::accumulate(this->agents.cbegin(), this->agents.cend(), 0.0,
                      [](double acc, const Agent<G, P> &agent) {
                        return acc + agent.phenotype.fitness;
                      });

  // Proportional selection
  for (std::size_t i = 0; i < params.pop_size; i++) {
    const double r = rng::uniform(thread_pool::thread_rng) * sum_fitness;
    double cumulative_fit = 0.0;

    for (const auto &agent : this->agents) {
      cumulative_fit += agent.phenotype.fitness;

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
void Population<G, P>::linear_rank_selection(const Parameters &params) {
  constexpr double sp = 1.5;
  const std::size_t n = params.pop_size;

  // Sort agent ids by their fitness in descending order
  // NOTE: we can do this in-place (i.e. without making a copy of the big agent
  // vector) because the weighted probability selection loop is independent of
  // order. Furthermore, we preserve the linearity and monotonicity of the
  // agent ids in the agents vector because the agents are overwritten by the
  // new agents vector (which is linear and monotonic in agent ids) after
  // selection
  std::sort(this->agents.begin(), this->agents.end(),
            [&](const auto &agent_a, const auto &agent_b) {
              return agent_a.phenotype.fitness >
                     agent_b.phenotype.fitness;
            });

  // Now that we sorted the agents, we create create an agent id -> rank map
  // so that we can easily look up an agent's rank (and thus its probability of
  // selection)
  std::unordered_map<std::int64_t, std::size_t> agent_id_rank_map;
  for (std::size_t i = 0; i < n; i++) {
    const auto &agent = this->agents[i];
    agent_id_rank_map[agent.id] = i;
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

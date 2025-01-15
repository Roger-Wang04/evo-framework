#pragma once

#include "evo/gpm.hh"
#include "evo/population.hh"
#include "evo/thread_pool.hh"

template <class G, class P>
  requires gpm::GPM<G, P>
Population<G, P>::Population(const Parameters &params, std::size_t n_threads,
                             std::size_t seed)
    : generation(0), largest_id(params.pop_size) {
  agents.reserve(params.pop_size);
  new_agents.reserve(params.pop_size);

  thread_pool::init_thread_pool_and_rngs(n_threads, seed, params);
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::init_random_population(const Parameters &params) {
  for (std::size_t i = 0; i < params.pop_size; i++) {
    agents.emplace_back(i, params, thread_pool::thread_rng);
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
Aggregate<double> Population<G, P>::evaluate_agents_parallel(
    const Parameters &params) {
  BS::multi_future<double> futures = thread_pool::pool.submit_sequence(
      std::size_t{0}, params.pop_size, [&](const std::size_t i) {
        Agent<G, P> &agent = agents[i];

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
  std::vector<double> agent_fitnesses;
  agent_fitnesses.reserve(agents.size());

  std::transform(agents.cbegin(), agents.cend(), std::back_inserter(agent_fitnesses),
                 [](const auto &agent) { return agent.phenotype.fitness; });

  roulette_wheel_selection(params, agent_fitnesses);
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::roulette_wheel_selection(
    const Parameters &params, const std::vector<double> &agent_fitnesses) {
  const double sum_fitness =
      std::accumulate(agent_fitnesses.cbegin(), agent_fitnesses.cend(), 0.0);

  // Proportional selection
  for (std::size_t i = 0; i < params.pop_size; i++) {
    const double r = rng::uniform(thread_pool::thread_rng) * sum_fitness;
    double cumulative_fit = 0.0;

    for (std::size_t agent_i = 0; agent_i < agents.size(); agent_i++) {
      const auto &agent = agents[agent_i];
      cumulative_fit += agent_fitnesses[agent_i];

      if (cumulative_fit >= r) {
        new_agents.emplace_back(largest_id, agent);
        largest_id += 1;

        break;
      }
    }
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::linear_rank_selection(
    const Parameters &params, const std::vector<double> &agent_fitnesses) {
  constexpr double sp = 1.5;
  const std::size_t n = params.pop_size;

  std::vector<std::size_t> idx(agent_fitnesses.size());
  iota(idx.begin(), idx.end(), 0);

  std::sort(idx.begin(), idx.end(), [&](std::size_t i, std::size_t j) {
    return agent_fitnesses[i] > agent_fitnesses[j];
  });

  // Now that we sorted the agents, we create create an agent id -> rank map
  // so that we can easily look up an agent's rank (and thus its probability of
  // selection)
  std::unordered_map<std::int64_t, std::size_t> agent_id_rank_map;
  for (std::size_t i = 0; i < n; i++) {
    const std::size_t agent_idx = idx[i];
    const auto &agent = agents[agent_idx];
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

    for (const auto &agent : agents) {
      const std::size_t agent_rank_idx = agent_id_rank_map[agent.id];
      const double agent_prob = rank_probabilities[agent_rank_idx];
      cum_prob += agent_prob;

      if (r < cum_prob) {
        new_agents.emplace_back(largest_id, agent);
        largest_id += 1;

        break;
      }
    }
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::mutate(const Parameters &params) {
  for (Agent<G, P> &new_agent : new_agents) {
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
  agents = std::move(new_agents);
  new_agents.reserve(agents.size());
  generation += 1;
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Population<G, P>::update_ancestry() {
  for (auto &agent : agents) {
    agent.ancestor = agent.id;
    agent.genotype.ancestry_callback();
  }
}

// Serialization functions
template <class G, class P>
  requires gpm::GPM<G, P>
void to_json(json &j, const Population<G, P> &pop) {
  j = json{{"generation", pop.generation},
           {"agents", pop.agents},
           {"largest_id", pop.largest_id}};
}

template <class G, class P>
  requires gpm::GPM<G, P>
void from_json(const json &j, Population<G, P> &pop) {
  j.at("generation").get_to(pop.generation);
  j.at("agents").get_to(pop.agents);
  j.at("largest_id").get_to(pop.largest_id);
}

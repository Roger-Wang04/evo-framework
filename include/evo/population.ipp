#pragma once

#include "evo/gpm.hh"
#include "evo/population.hh"
#include "evo/rng.hh"
#include "thirdparty/BS_thread_pool.hpp"

#include <cassert>
#include <iostream>
#include <iterator>

thread_local rng::RNG thread_rng;

BS::thread_pool pool;

void init_thread_pool_and_rngs(std::size_t n_threads, std::size_t seed) {
  std::vector<rng::RNG> rngs = rng::init_parallel_rngs(n_threads, seed);

  // Main thread RNG
  thread_rng = rngs[0];

  pool.reset(n_threads, [rngs] {
    auto thread_idx = BS::this_thread::get_index();

    if (thread_idx == std::nullopt) {
      std::cerr << "Failed to get thread index, crashing\n";
      exit(-1);
    }

    // Child thread RNG
    thread_rng = rngs[1 + *thread_idx];
  });
}

template<class G, class P>
requires gpm::GPM<G, P>
Population<G, P>::Population(const Parameters &params, std::size_t n_threads, std::size_t seed) {
  this->generation = 0;
  this->agents.reserve(params.pop_size);
  this->new_agents.reserve(params.pop_size);
  this->largest_id = (std::int64_t)params.pop_size;

  init_thread_pool_and_rngs(n_threads, seed);
}

template<class G, class P>
requires gpm::GPM<G, P>
void Population<G, P>::init_random_population(const Parameters &params) {
  for (std::size_t i = 0; i < params.pop_size; i++) {
    Agent<G, P> random_agent(i, params, thread_rng);
    this->agents.push_back(std::move(random_agent));
  }
}

template<class G, class P>
requires gpm::GPM<G, P>
Aggregate<double> Population<G, P>::evaluate_agents_parallel(const Parameters &params) {
  BS::multi_future<double> futures = pool.submit_sequence(std::size_t{0}, params.pop_size, [&](const std::size_t i) {
    Agent<G, P> &agent = this->agents[i];

    agent.phenotype.from_genotype(agent.genotype, params, thread_rng);
    agent.phenotype.determine_fitness(params);
    agent.fitness = agent.phenotype.fitness;

    if (agent.fitness < 1.0) {
      LOG_S(ERROR) << "got bad fitness " << agent.fitness;
      exit(1);
    }

    return agent.fitness;
  });
  std::vector<double> fitness_data = futures.get();

  return Aggregate(fitness_data);
}

template<class G, class P>
requires gpm::GPM<G, P>
void Population<G, P>::selection(const Parameters &params) {
  // Sum of all agent's fitness, to be used in proportional selection
  const double sum_fit = std::accumulate(
    this->agents.begin(),
    this->agents.end(),
    0.0,
    [](double accum, Agent<G, P> &agent) {
      return accum + agent.fitness;
    }
  );

  // Proportional selection
  for (std::size_t i = 0; i < params.pop_size; i++) {
    const double r = rng::uniform(thread_rng) * sum_fit;
    double cum_fit = 0.0;

    for (const auto &agent : this->agents) {
      cum_fit += agent.phenotype.fitness;

      if (cum_fit >= r) {
        Agent<G, P> progeny(this->largest_id, params, agent);
        this->new_agents.push_back(std::move(progeny));
        this->largest_id += 1;

        break;
      }
    }
  }
}

template<class G, class P>
requires gpm::GPM<G, P>
void Population<G, P>::mutate(const Parameters &params) {
  for (Agent<G, P> &new_agent : this->new_agents) {
    pool.detach_task([&new_agent, &params] {
      new_agent.genotype.mutate(params, thread_rng);
    });
  }

  pool.wait();
}

template<class G, class P>
requires gpm::GPM<G, P>
void Population<G, P>::next_generation() {
  // Move mutated population into new population
  this->agents = std::move(this->new_agents);
  this->new_agents.reserve(this->agents.size());
  this->generation += 1;
}

template<class G, class P>
requires gpm::GPM<G, P>
void Population<G, P>::persist_ancestry(Serializer &serializer, std::size_t generation_of_ancestry) {
  if (this->generation > 0) {
    std::unordered_set<std::int64_t> ancestor_ids_to_save;
    ancestor_ids_to_save.reserve(this->agents.size());

    for (auto &agent : this->agents) {
      auto anc_tag = agent.ancestor;

      if (!this->ancestors.contains(anc_tag)) {
        std::cerr << "Ancestry error: ancestors map does not contain anc_tag =" << anc_tag;
        exit(1);
      }

      // TODO: persist in csv format

      ancestor_ids_to_save.insert(anc_tag);
    }
  }

  this->update_ancestry();
}

template<class G, class P>
requires gpm::GPM<G, P>
void Population<G, P>::update_ancestry() {
  for (auto &agent : this->agents) {
    this->ancestors[agent.id] = agent.ancestor;
    agent.ancestor = agent.id;
  }
}

// Serialization functions
template<class G, class P>
requires gpm::GPM<G, P>
void to_json(json &j, const Population<G, P> &pop) {
  j = json{
    {"generation", pop.generation},
    {"agents", pop.agents},
    {"ancestors", pop.ancestors},
    {"largest_id", pop.largest_id},
  };
}

template<class G, class P>
requires gpm::GPM<G, P>
void from_json(const json &j, Population<G, P> &pop) {
  j.at("generation").get_to(pop.generation);
  j.at("agents").get_to(pop.agents);
  j.at("ancestors").get_to(pop.ancestors);
  j.at("largest_id").get_to(pop.largest_id);
}

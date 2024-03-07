#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/noop.hh"
#include "evo/population.hh"

#include "noop_genotype.hh"

#include <gtest/gtest.h>

using Genotype = NoopGenotype;
using Phenotype = NoopPhenotype<Genotype>;

TEST(Population, InitRandomPopulation) {
  Parameters params;

  // Initialize random initial population
  Population<Genotype, Phenotype> population(params, 2, 238232);
  population.init_random_population(params);

  for (std::size_t i = 0; i < params.pop_size; i++) {
    ASSERT_EQ(population.agents[i].id, i);
    ASSERT_EQ(population.agents[i].ancestor, -1);
  }

  ASSERT_EQ(population.largest_id, params.pop_size);

  ASSERT_EQ(population.agents.size(), params.pop_size);
}

TEST(Population, AdvancePopulationGeneration) {
  Parameters params;

  // Initialize random initial population
  Population<Genotype, Phenotype> population(params, 2, 238232);
  population.init_random_population(params);

  auto prev_pop_agents = population.agents;

  // At the start of a generation, new_agents should be empty
  ASSERT_TRUE(population.new_agents.empty());

  population.selection(params);

  // Only after selection should new_agents be filled
  ASSERT_FALSE(population.new_agents.empty());

  population.mutate(params);

  population.next_generation();

  // Again, at the start of a new genreation new_agents should be empty
  ASSERT_TRUE(population.new_agents.empty());

  // Generation number advanced
  ASSERT_EQ(population.generation, 1);

  for (std::size_t i = 0; i < population.agents.size(); i++) {
    auto &previous_agent = prev_pop_agents[i];
    auto &current_agent = population.agents[i];

    // Agent id advanced
    ASSERT_NE(previous_agent.id, current_agent.id);

    // Agents in new generation should have a parent id of one of the agents from
    // the previous generation
    ASSERT_NE(current_agent.parent_id, -1);
    ASSERT_GE(current_agent.parent_id, 0);
    ASSERT_LT(current_agent.parent_id, params.pop_size);
  }
}

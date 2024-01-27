#include <iostream>
#include <loguru.hpp>

#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/cell_1d.hh"
#include "evo/population.hh"
#include "evo/rng.hh"

using Genotype = LinearGenome;
using Phenotype = Cell1DPhenotype;

int main (int argc, char *argv[]) {
  // Logging setup
  loguru::g_preamble_date = false;
  loguru::g_preamble_uptime = false;
  loguru::g_preamble_thread = false;
  loguru::init(argc, argv);

  Parameters params;

  // Initialize random initial population
  Population<Genotype, Phenotype> population(params, 4, 238232);
  population.init_random_population(params);

  for (std::size_t t = 0; t < params.n_generations; t++) {
    Aggregate fitness_agg = population.evaluate_agents_parallel(params);

    if (t % 5 == 0) {
      LOG_F(INFO, "[Gen %lu] Fitess: Max: %.2f, Min: %.2f, Mean: %.2f ± %.2f",
        t, fitness_agg.max, fitness_agg.min, fitness_agg.mean, fitness_agg.stddev
      );
    }
  }

  return 0;
}

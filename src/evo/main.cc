#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/cell_1d.hh"
#include "evo/population.hh"
#include "evo/rng.hh"

#include <iostream>
#include <loguru.hpp>
#include <chrono>

using Genotype = LinearGenome;
using Phenotype = Cell1DPhenotype;

int main (int argc, char *argv[]) {
  // Logging setup
  loguru::g_preamble_header = false;
  loguru::g_preamble_date = false;
  loguru::g_preamble_uptime = false;
  loguru::g_preamble_thread = false;
  loguru::init(argc, argv);

  Parameters params;

  // Initialize random initial population
  Population<Genotype, Phenotype> population(params, 4, 238232);
  population.init_random_population(params);

  for (std::size_t t = 0; t <= params.n_generations; t++) {
    auto t1 = std::chrono::high_resolution_clock::now();
    Aggregate fitness_agg = population.evaluate_agents_parallel(params);
    auto t2 = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double> elapsed = t2 - t1;

    if (t % 5 == 0) {
      LOG_F(INFO, "[Gen %lu] Fitess: Max: %.2f, Min: %.2f, Mean: %.2f ± %.2f | Time: %.2fs",
        t, fitness_agg.max, fitness_agg.min, fitness_agg.mean, fitness_agg.stddev,
        elapsed.count()
      );
    }

    population.selection(params);
    population.mutate(params);
    population.next_generation();
  }

  return 0;
}

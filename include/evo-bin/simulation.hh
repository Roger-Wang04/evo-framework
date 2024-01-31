#pragma once

#include "evo/phenotypes/cell_1d.hh"
#include "evo/genotypes/linear_genome.hh"
#include "evo/gpm.hh"
#include "evo/parameters.hh"
#include "evo/population.hh"
#include "evo-bin/cli.hh"

template<class G, class P> requires gpm::GPM<G, P>
class Simulation {
public:
  Parameters params;
  Population<G, P> population;
  std::size_t generation_start;
  std::size_t generation_end;
  std::optional<std::string> parameters_file_used;

  Simulation() {}
  void new_run(
    const std::string output_dir,
    const std::optional<std::string> run_name,
    std::size_t n_threads,
    std::uint64_t seed
  );
  void recover_run(
    const std::string recover_run_dir,
    std::size_t n_threads,
    std::uint64_t seed
  );
};

/**
 * @brief Create a new simulation state with a randomly initialised population.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param output_dir Output directory
 * @param run_name Run name
 * @param n_threads Number of threads to use
 * @param seed RNG seed
 */
template<class G, class P> requires gpm::GPM<G, P>
void Simulation<G, P>::new_run(
  std::string output_dir,
  std::optional<std::string> run_name,
  std::size_t n_threads,
  std::uint64_t seed
) { 
  this->params = Parameters();

  P::pre_run(params);

  // Initialize random initial population
  this->population = std::move(Population<G, P>(params, n_threads, seed));
  this->population.init_random_population(params);

  this->generation_start = 0;
  this->generation_end = params.n_generations;
}

/**
 * @brief Recover a simulation state from the last generation of a saved run.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param recover_run_dir Path to saved run directory
 * @param n_threads Number of threads to use
 * @param seed RNG seed
 */
template<class G, class P> requires gpm::GPM<G, P>
void Simulation<G, P>::recover_run(
  std::string recover_run_dir,
  std::size_t n_threads,
  std::uint64_t seed
) { 
  std::cout << "TODO\n";
  exit(1);
}

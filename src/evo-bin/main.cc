#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/cell_1d.hh"
#include "evo/population.hh"
#include "evo/rng.hh"

#include "evo-bin/cli.hh"
#include "evo-bin/simulation.hh"

#include <loguru.hpp>
#include <iostream>
#include <chrono>

// Genotype and phenotype to use
using Genotype = LinearGenome;
using Phenotype = Cell1DPhenotype;

void init_logging(int argc, char *argv[]);

int main (int argc, char *argv[]) {
  // Parse command-line arguments
  CLIArgs cli_args(argc, argv);

  std::cout << "CLI argument values:\n";
  std::cout << "----------------------------------\n";
  std::cout << cli_args;
  std::cout << "----------------------------------\n";

  init_logging(argc, argv);

  // Get user seed if passed, otherwise use current UNIX timestamp as seed
  std::uint64_t rng_seed = rng::get_user_seed_or_use_unix_time(cli_args.seed);
  LOG_F(INFO, "RNG seed: %lu\n", rng_seed);

  // Initialise the simulation state based on cli arguments. If the --recover-run
  // argument is passed, it will try to recover a run from the given directory,
  // otherwise it will initialise a new run
  Simulation<Genotype, Phenotype> s;
  if (cli_args.recover_run) {
    // Load population and parameters state from a run directory
    LOG_S(INFO) << "Recovering run from" << *cli_args.recover_run << '\n';

    s.recover_run(
      *cli_args.recover_run,
      cli_args.n_threads,
      rng_seed
    );
  } else {
    // Initialise a new run
    LOG_S(INFO) << "Initialising new run\n";

    s.new_run(
      cli_args.output_dir,
      cli_args.run_name,
      cli_args.n_threads,
      rng_seed
    );
  }

  // Parse parameter file if given as CLI argument. This takes priority over
  // the parameters loaded when recovering a run
  if (cli_args.parameter_file) {
    // TODO: load parameters from file and override s.params
    s.parameters_file_used = *cli_args.parameter_file;
  }

  if (auto parameter_file = s.parameters_file_used) {
    LOG_S(INFO) << "Using parameters from file " << *parameter_file << '\n';
  }

  for (std::size_t t = s.generation_start; t <= s.generation_end; t++) {
    auto t1 = std::chrono::high_resolution_clock::now();
    Aggregate fitness_agg = s.population.evaluate_agents_parallel(s.params);
    auto t2 = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double> elapsed = t2 - t1;

    if (t % 5 == 0) {
      LOG_F(INFO, "[Gen %lu] Fitess: Max: %.2f, Min: %.2f, Mean: %.2f ± %.2f | Time: %.2fs",
        t, fitness_agg.max, fitness_agg.min, fitness_agg.mean, fitness_agg.stddev,
        elapsed.count()
      );
    }

    s.population.selection(s.params);
    s.population.mutate(s.params);
    s.population.next_generation();
  }

  return 0;
}

void init_logging(int argc, char *argv[]) {
  loguru::g_preamble_header = false;
  loguru::g_preamble_date = false;
  loguru::g_preamble_uptime = false;
  loguru::g_preamble_thread = false;
  loguru::init(argc, argv);
}

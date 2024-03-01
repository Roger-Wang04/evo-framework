#include "evo/gpm.hh"
#include "evo/phenotypes/petal/petal.hh"
#include "evo/rng.hh"
#include "evo-bin/cli.hh"
#include "evo-bin/simulation.hh"

#include <loguru.hpp>
#include <iostream>
#include <chrono>

// Genotype and phenotype to use
using Genotype = LinearGenome;
using Phenotype = PetalPhenotype;

void init_logging(int argc, char *argv[]);

int main(int argc, char *argv[]) {
  // Parse command-line arguments
  CLIArgs cli_args(argc, argv);

  std::cout << "CLI argument values:\n";
  std::cout << "----------------------------------\n";
  std::cout << cli_args;
  std::cout << "----------------------------------\n";

  // Set CLI arguments that have defaults to their default value if they're not
  // given
  cli_args.set_defaults();

  init_logging(argc, argv);

  // Get user seed if passed, otherwise use current UNIX timestamp as seed
  std::uint64_t rng_seed = rng::get_user_seed_or_use_unix_time(cli_args.seed);
  LOG_F(INFO, "RNG seed: %lu", rng_seed);

  // Initialise the simulation state based on cli arguments. If the --recover-run
  // argument is passed, it will try to recover a run from the given directory,
  // otherwise it will initialise a new run
  Simulation<Genotype, Phenotype> s;
  if (cli_args.recover_run) {
    // Load population and parameters state from a run directory
    LOG_S(INFO) << "Recovering run from " << *cli_args.recover_run;

    s.recover_run(
      *cli_args.recover_run,
      *cli_args.n_threads,
      rng_seed
    );
  } else {
    // Initialise a new run
    LOG_S(INFO) << "Initialising new run";

    s.new_run(
      *cli_args.output_dir,
      *cli_args.run_name,
      *cli_args.n_threads,
      rng_seed
    );
  }

  // Parse parameter file if given as CLI argument. This takes priority over
  // the parameters loaded when recovering a run
  if (cli_args.parameter_file) {
    s.set_parameters_from_json_file(*cli_args.parameter_file);

    s.parameters_file_used = *cli_args.parameter_file;
  }

  // Number of generations passed through CLI args takes precedence over parameter
  // file
  if (cli_args.n_generations) {
    s.params.n_generations = *cli_args.n_generations;
    s.generation_end = *cli_args.n_generations;
  }

  if (auto parameter_file = s.parameters_file_used) {
    LOG_S(INFO) << "Using parameters from file " << *parameter_file;
  }

  // Overwrite certain keys by JSON merge patch if given
  if (cli_args.overwrite_parameters_json) {
    s.overwrite_parameters_json(*cli_args.overwrite_parameters_json);
  }

  LOG_S(INFO) << "Parameters: " << ((json)s.params).dump();

  for (std::size_t t = s.generation_start; t <= s.generation_end; t++) {
    // Develop and evaluate agents in parallel
    auto t1 = std::chrono::high_resolution_clock::now();
    Aggregate fitness_agg = s.population.evaluate_agents_parallel(s.params);
    auto t2 = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double> elapsed = t2 - t1;

    if (t % 5 == 0) {
      LOG_F(INFO, "[Gen %lu] Fitness: Max: %.2f, Min: %.2f, Mean: %.2f ± %.2f | Time: %.2fs",
        t, fitness_agg.max, fitness_agg.min, fitness_agg.mean, fitness_agg.stddev,
        elapsed.count()
      );
    }

    if (t % s.params.freq_save_data == 0) {
      // Persist population
      const json population_json = s.population;
      std::string pop_filename = "population_" + std::to_string(t) + ".json";

      s.serializer.persist_json_in_dir(pop_filename, population_json);

      // Persist phenotype of best agent
      const auto &best_agent = s.population.agents[fitness_agg.max_idx];
      json best_agent_json;
      best_agent_json["agent"] = best_agent;
      best_agent_json["phenotype"] = best_agent.phenotype;
      std::string best_agent_filename = "best_agent_" + std::to_string(t) + ".json";

      s.serializer.persist_json_in_dir(best_agent_filename, best_agent_json);

      // TODO: population statistics (?)

      s.population.update_ancestry();
    }

    // Selection, mutation, and initialise the next generation's population
    s.population.selection(s.params);
    s.population.mutate(s.params);
    s.population.next_generation();
  }

  return 0;
}

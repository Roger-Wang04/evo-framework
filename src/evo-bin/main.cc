#include <chrono>
#include <filesystem>
#include <iostream>
#include <loguru.hpp>

#include "evo-bin/cli.hh"
#include "evo/simulation.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/rng.hh"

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

  // Initialise the simulation state based on cli arguments. If the
  // --recover-run argument is passed, it will try to recover a run from the
  // given directory, otherwise it will initialise a new run
  Simulation<Genotype, Phenotype> s = [&]() {
    if (cli_args.recover_run) {
      // Load population and parameters state from a run directory
      LOG_S(INFO) << "Recovering run from " << *cli_args.recover_run;

      return Simulation<Genotype, Phenotype>(
          *cli_args.recover_run, cli_args.parameter_file,
          cli_args.overwrite_parameters_json,
          cli_args.init_population_file,
          *cli_args.n_threads, rng_seed);
    } else {
      // Initialise a new run
      LOG_S(INFO) << "Initialising new run";

      return Simulation<Genotype, Phenotype>(
          *cli_args.output_dir, *cli_args.run_name, cli_args.parameter_file,
          cli_args.overwrite_parameters_json, cli_args.overwrite_output_dir,
          cli_args.init_population_file,
          *cli_args.n_threads, rng_seed);
    }
  }();

  // Number of generations passed through CLI args takes precedence over
  // parameter file
  if (cli_args.n_generations) {
    s.params.n_generations = *cli_args.n_generations;
    s.generation_end = *cli_args.n_generations;
  }

  if (auto parameter_file = s.parameters_file_used) {
    LOG_S(INFO) << "Using parameters from file " << *parameter_file;
  }

  LOG_S(INFO) << "Parameters: " << ((json)s.params).dump();

  for (std::size_t t = s.generation_start; t <= s.generation_end; t++) {
    // Develop and evaluate agents in parallel
    auto t1 = std::chrono::high_resolution_clock::now();
    Aggregate fitness_agg = s.population.evaluate_agents_parallel(s.params);
    auto t2 = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double> elapsed = t2 - t1;

    if (t % 5 == 0) {
      LOG_F(INFO,
            "[Gen %lu] Fitness: Max: %.4g (%lu), Min: %.3g, Mean: %.3g ± %.3g "
            "| Time: %.2fs",
            t, fitness_agg.max, fitness_agg.max_idx, fitness_agg.min,
            fitness_agg.mean, fitness_agg.stddev, elapsed.count());
    }

    if (t % s.params.freq_save_data == 0) {
      // Persist population
      const json population_json = s.population;
      std::string pop_filename = "population_" + std::to_string(t) + ".cbor";

      s.serializer.persist_cbor_in_dir(pop_filename, population_json);

      // Persist phenotype of best agent
      const auto &best_agent = s.population.agents[fitness_agg.max_idx];
      json best_agent_json = best_agent;
      best_agent_json["phenotype"] = best_agent.phenotype.json_verbose();

      std::string best_agent_filename =
          "best_agent_" + std::to_string(t) + ".json";
      s.serializer.persist_json_in_dir(best_agent_filename, best_agent_json);

      s.population.update_ancestry();
    }

    // Selection, mutation, and initialise the next generation's population
    s.population.selection(s.params);
    s.population.mutate(s.params);
    s.population.next_generation();
  }

  return 0;
}

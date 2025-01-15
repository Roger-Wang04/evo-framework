#pragma once

#include <loguru.hpp>
#include <regex>

#include "evo/gpm.hh"
#include "evo/parameters.hh"
#include "evo/simulation.hh"

/**
 * @brief Create a new simulation state with a randomly initialised population.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param output_dir Output directory
 * @param run_name Run name
 * @param parameter_file Optional path to parameter file
 * @param overwrite_parameters_json Optional JSON patch of parameters to
 * overwrite
 * @param overwrite_output_dir Whether or not to overwrite existing simulation
 * data
 * @param init_population_file Optional path to initial population
 * @param n_threads Number of threads to use
 * @param seed RNG seed
 */
template <class G, class P>
  requires gpm::GPM<G, P>
Simulation<G, P>::Simulation(const std::string &output_dir,
                             const std::string &run_name,
                             const std::optional<std::string> &parameter_file,
                             const std::optional<json> &overwrite_parameters_json,
                             bool overwrite_output_dir,
                             const std::optional<std::string> &init_population_file,
                             std::size_t n_threads, std::uint64_t seed)
    : serializer(Serializer(fs::path(output_dir) / fs::path(run_name))),
      generation_start(0) {
  // Make sure we don't overwrite existing simulation data by default
  if (fs::is_directory(serializer.output_dir)) {
    if (overwrite_output_dir) {
      LOG_S(WARNING) << "Output directory " << serializer.output_dir
                     << " already exists, but overwrite flag given so "
                        "overwriting contents of directory.";
    } else {
      LOG_S(ERROR) << "Output directory " << serializer.output_dir
                   << " already exists, exiting.";
      exit(1);
    }
  }

  fs::create_directories(serializer.output_dir);
  LOG_S(INFO) << "Creating run output directory " << serializer.output_dir;

  // Load parameters
  load_parameters({}, parameter_file, overwrite_parameters_json);

  // Save parameters to parameter file in output directory
  // (default Parameters constructor sets up default parameters)
  serializer.persist_json_in_dir("parameters.json", params, true);

  // Prerun callback _before_ population gets created
  P::pre_run(params);

  if (const auto pop_file = init_population_file) {
    set_population_from_file(*pop_file, n_threads, seed);
  } else {
    // Initialize random initial population
    population = Population<G, P>(params, n_threads, seed);
    population.init_random_population(params);
  }

  population.generation = 0;
  generation_start = 0;
  generation_end = params.n_generations;
}

/**
 * @brief Recover a simulation state from the last generation of a saved run.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param recover_run_dir Path to saved run directory
 * @param parameter_file Optional path to parameter file
 * @param overwrite_parameters_json Optional JSON patch of parameters to
 * overwrite
 * @param init_population_file Optional path to initial population
 * @param n_threads Number of threads to use
 * @param seed RNG seed
 */
template <class G, class P>
  requires gpm::GPM<G, P>
Simulation<G, P>::Simulation(const std::string &recover_run_dir,
                             const std::optional<std::string> &parameter_file,
                             const std::optional<json> &overwrite_parameters_json,
                             const std::optional<std::string> &init_population_file,
                             std::size_t n_threads, std::uint64_t seed)
    : serializer(Serializer(fs::path(recover_run_dir))) {
  if (!fs::is_directory(serializer.output_dir)) {
    LOG_S(ERROR) << "Invalid directory " << serializer.output_dir << '\n';
    exit(1);
  }

  // Load parameters
  load_parameters(recover_run_dir, parameter_file, overwrite_parameters_json);

  // Prerun callback _before_ population gets created
  P::pre_run(params);

  // Find the population of the last generation
  std::size_t last_run_gen = find_run_last_generation(serializer.output_dir);

  if (const auto pop_file = init_population_file) {
    LOG_S(WARNING) << "Recovering population from file with recover run "
                      "argument, usually you don't want this."
                      "Please double check if this is desired behaviour.";

    set_population_from_file(*pop_file, n_threads, seed);
    population.generation = last_run_gen + 1;
  } else {
    LOG_S(INFO) << "Recovering population from generation " << last_run_gen;

    std::string recover_pop_file =
        "population_" + std::to_string(last_run_gen) + ".cbor";

    set_population_from_file(serializer.output_dir / recover_pop_file, n_threads,
                             seed);

    // Advance to next generation
    population.selection(params);
    population.mutate(params);
    population.next_generation();
  }

  generation_start = last_run_gen + 1;
  generation_end = params.n_generations;

  LOG_S(INFO) << "Continuing at generation " << generation_start;
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Simulation<G, P>::set_parameters_from_json_file(
    const fs::path &param_file_path) {
  json params_json = serializer.load_json(param_file_path);
  params = params_json.template get<Parameters>();
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Simulation<G, P>::set_population_from_file(const fs::path &population_file,
                                                std::size_t n_threads,
                                                std::uint64_t seed) {
  LOG_S(INFO) << "Recovering population from file " << population_file;

  json population_json = serializer.load_cbor(population_file);

  population = Population<G, P>(params, n_threads, seed);
  from_json(population_json, population);

  // Initialise ancestry
  population.update_ancestry();
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Simulation<G, P>::load_parameters(
    const std::optional<std::string> &recover_run_dir,
    const std::optional<std::string> &parameter_file,
    const std::optional<json> &overwrite_parameters_json) {
  if (parameter_file) {
    // Load from given parameter file path if given as cli argument
    set_parameters_from_json_file(*parameter_file);
    parameters_file_used = *parameter_file;
  } else if (recover_run_dir) {
    // Otherwise, if we are recovering a run, load the parameter file from the
    // recover run directory
    fs::path params_file_path(serializer.output_dir / "parameters.json");
    set_parameters_from_json_file(params_file_path);
  }

  // Overwrite certain keys by JSON merge patch if given
  if (overwrite_parameters_json) {
    params = json_patch_parameters(params, *overwrite_parameters_json);
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
std::size_t Simulation<G, P>::find_run_last_generation(const fs::path &run_dir) {
  std::regex re("population_([0-9]+)\\.cbor");
  int last_gen = 0;

  for (const auto &entry : fs::directory_iterator(run_dir)) {
    std::string filename = entry.path();
    std::cmatch m;

    if (std::regex_search(filename.c_str(), m, re)) {
      int gen = stoi(m[1]);
      if (gen > last_gen) {
        last_gen = gen;
      }
    }
  }

  return last_gen;
}

void init_logging(int argc, char *argv[]) {
  loguru::g_preamble_header = false;
  loguru::g_preamble_date = false;
  loguru::g_preamble_file = false;
  loguru::g_preamble_uptime = false;
  loguru::g_preamble_thread = false;
  loguru::init(argc, argv);
}

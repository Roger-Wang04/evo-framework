#pragma once

#include <loguru.hpp>
#include <regex>

#include "evo/simulation.hh"
#include "evo/gpm.hh"
#include "evo/parameters.hh"

/**
 * @brief Create a new simulation state with a randomly initialised population.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param output_dir Output directory
 * @param run_name Run name
 * @param parameter_file Optional path to parameter file
 * @param overwrite_parameters_json Optional JSON patch of parameters to overwrite
 * @param overwrite_output_dir Whether or not to overwrite existing simulation data
 * @param n_threads Number of threads to use
 * @param seed RNG seed
 */
template <class G, class P>
  requires gpm::GPM<G, P>
Simulation<G, P>::Simulation(
    const std::string &output_dir,
    const std::string &run_name,
    const std::optional<std::string> &parameter_file,
    const std::optional<json> &overwrite_parameters_json,
    bool overwrite_output_dir,
    std::size_t n_threads,
    std::uint64_t seed)
    : serializer(Serializer(fs::path(output_dir) / fs::path(run_name))),
      generation_start(0) {
  // Make sure we don't overwrite existing simulation data by default
  if (fs::is_directory(this->serializer.output_dir)) {
    if (overwrite_output_dir) {
      LOG_S(WARNING) << "Output directory "
        << this->serializer.output_dir << " already exists, but overwrite flag given so overwriting contents of directory.";
    } else {
      LOG_S(ERROR) << "Output directory "
        << this->serializer.output_dir << " already exists, exiting.";
      exit(1);
    }
  }

  fs::create_directories(this->serializer.output_dir);
  LOG_S(INFO) << "Creating run output directory "
              << this->serializer.output_dir;

  // Load parameters
  this->load_parameters({}, parameter_file, overwrite_parameters_json);

  // Save parameters to parameter file in output directory
  // (default Parameters constructor sets up default parameters)
  this->serializer.persist_json_in_dir("parameters.json", this->params, true);

  // Prerun callback _before_ population gets created
  P::pre_run(this->params);

  // Initialize random initial population
  this->population = Population<G, P>(this->params, n_threads, seed);
  this->population.init_random_population(this->params);

  this->generation_end = this->params.n_generations;
}

/**
 * @brief Recover a simulation state from the last generation of a saved run.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param recover_run_dir Path to saved run directory
 * @param parameter_file Optional path to parameter file
 * @param overwrite_parameters_json Optional JSON patch of parameters to overwrite
 * @param n_threads Number of threads to use
 * @param seed RNG seed
 */
template <class G, class P>
  requires gpm::GPM<G, P>
Simulation<G, P>::Simulation(
    const std::string &recover_run_dir,
    const std::optional<std::string> &parameter_file,
    const std::optional<json> &overwrite_parameters_json,
    std::size_t n_threads,
    std::uint64_t seed)
    : serializer(Serializer(fs::path(recover_run_dir))) {
  if (!fs::is_directory(this->serializer.output_dir)) {
    LOG_S(ERROR) << "Invalid directory " << this->serializer.output_dir << '\n';
    exit(1);
  }

  // Load parameters
  this->load_parameters(recover_run_dir, parameter_file,
                        overwrite_parameters_json);

  // Prerun callback _before_ population gets created
  P::pre_run(this->params);

  // Find the population of the last generation
  std::size_t last_run_gen =
      find_run_last_generation(this->serializer.output_dir);
  LOG_S(INFO) << "Recovering from generation " << last_run_gen;

  std::string pop_file_name =
      "population_" + std::to_string(last_run_gen) + ".cbor";

  json population_json =
      this->serializer.load_cbor(this->serializer.output_dir / pop_file_name);

  this->population = Population<G, P>(this->params, n_threads, seed);
  from_json(population_json, this->population);

  // Advance to next generation
  this->population.update_ancestry();
  this->population.selection(this->params);
  this->population.mutate(this->params);
  this->population.next_generation();

  this->generation_start = last_run_gen + 1;
  this->generation_end = this->params.n_generations;

  LOG_S(INFO) << "Continuing at generation " << this->generation_start;
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Simulation<G, P>::set_parameters_from_json_file(
    const fs::path &param_file_path) {
  json params_json = this->serializer.load_json(param_file_path);
  this->params = params_json.template get<Parameters>();
}

template <class G, class P>
  requires gpm::GPM<G, P>
void Simulation<G, P>::load_parameters(
    const std::optional<std::string> &recover_run_dir,
    const std::optional<std::string> &parameter_file,
    const std::optional<json> &overwrite_parameters_json) {
  if (parameter_file) {
    // Load from given parameter file path if given as cli argument
    this->set_parameters_from_json_file(*parameter_file);
    this->parameters_file_used = *parameter_file;
  } else if (recover_run_dir) {
    // Otherwise, if we are recovering a run, load the parameter file from the
    // recover run directory
    fs::path params_file_path(this->serializer.output_dir / "parameters.json");
    this->set_parameters_from_json_file(params_file_path);
  }

  // Overwrite certain keys by JSON merge patch if given
  if (overwrite_parameters_json) {
    this->params = json_patch_parameters(this->params, *overwrite_parameters_json);
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
std::size_t Simulation<G, P>::find_run_last_generation(
    const fs::path &run_dir) {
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

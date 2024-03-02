#pragma once

#include <filesystem>

#include "evo/gpm.hh"
#include "evo/parameters.hh"
#include "evo/population.hh"
#include "evo/serializer.hh"

namespace fs = std::filesystem;

template <class G, class P>
  requires gpm::GPM<G, P>
class Simulation {
 public:
  Parameters params;
  Population<G, P> population;
  std::size_t generation_start;
  std::size_t generation_end;
  std::optional<std::string> parameters_file_used;
  Serializer serializer;

  Simulation() {}
  void new_run(const std::string &output_dir, const std::string &run_name,
               const std::optional<std::string> &parameter_file,
               const std::optional<json> &overwrite_parameters_json,
               std::size_t n_threads, std::uint64_t seed);
  void recover_run(const std::string &recover_run_dir,
                   const std::optional<std::string> &parameter_file,
                   const std::optional<json> &overwrite_parameters_json,
                   std::size_t n_threads, std::uint64_t seed);
  void set_parameters_from_json_file(const fs::path &param_file_path);
  void load_parameters(const std::optional<std::string> &recover_run_dir,
                       const std::optional<std::string> &parameter_file,
                       const std::optional<json> &overwrite_parameters_json);
  static std::size_t find_run_last_generation(const fs::path &run_dir);
  void overwrite_parameters_json(const json &overwritten_params);
};

void init_logging(int argc, char *argv[]);

#include "evo/simulation.ipp"

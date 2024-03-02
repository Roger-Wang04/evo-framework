#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <thirdparty/json.hpp>

using json = nlohmann::json;

const std::string DEFAULT_OUTPUT_DIR = "./results";
const std::size_t DEFAULT_N_THREADS = 1;

class CLIArgs {
 public:
  std::optional<std::string> parameter_file;
  std::optional<json> overwrite_parameters_json;
  std::optional<std::string> output_dir;
  std::optional<std::string> run_name;
  std::optional<std::string> recover_run;
  std::optional<std::size_t> n_threads;
  std::optional<std::uint64_t> seed;
  std::optional<std::size_t> n_generations;

  CLIArgs(int argc, char* argv[]);

  void set_defaults();
  std::string generate_unique_run_name();

  friend std::ostream& operator<<(std::ostream &out, const CLIArgs &cli_args);
};

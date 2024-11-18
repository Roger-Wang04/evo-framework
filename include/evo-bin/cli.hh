#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <thirdparty/json.hpp>
#include <iostream>

using json = nlohmann::json;

const std::string DEFAULT_OUTPUT_DIR = "./results";
const std::size_t DEFAULT_N_THREADS = 1;

class CLIArgs {
 public:
  std::optional<std::string> parameter_file;
  std::optional<json> overwrite_parameters_json;
  bool overwrite_output_dir{false};
  std::optional<std::string> output_dir;
  std::optional<std::string> run_name;
  std::optional<std::string> recover_run;
  std::optional<std::size_t> n_threads;
  std::optional<std::uint64_t> seed;
  std::optional<std::string> init_population_file;
  std::optional<std::size_t> n_generations;

  CLIArgs(int argc, char* argv[]);

  void set_defaults();
  std::string generate_unique_run_name();

  friend std::ostream& operator<<(std::ostream &out, const CLIArgs &cli_args);
};

template <class T>
inline std::optional<T> parse_optional_integral(const char *optarg) {
  std::istringstream iss = std::istringstream(optarg);
  T val{};

  iss >> val;

  if (iss.fail()) {
    std::cerr << "Invalid argument value '" << optarg << "'\n";
    exit(1);
  }

  return val;
}


template <class T>
inline void print_optional(std::ostream &os, const std::optional<T> &opt) {
  if (opt) {
    os << *opt;
  } else {
    os << "none";
  }
}

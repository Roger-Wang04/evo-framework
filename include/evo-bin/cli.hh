#pragma once

#include <optional>
#include <string>

class CLIArgs {
public:
  std::optional<std::string> parameter_file;
  std::string output_dir;
  std::optional<std::string> run_name;
  std::optional<std::string> recover_run;
  std::size_t n_threads;
  std::optional<std::uint64_t> seed;

  CLIArgs(int argc, char *argv[]);

  friend std::ostream& operator<<(std::ostream& out, const CLIArgs &cli_args);
};

#pragma once

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>

#include "evo/serializer.hh"

namespace fs = std::filesystem;

enum class AnalysisType { Develop, Prune, DeleteGene };

class BaseCLIArgs {
 public:
  std::optional<std::int64_t> agent_id;
  std::optional<std::string> run_dir;
  std::optional<std::size_t> generation;
  std::optional<std::string> parameter_file;
  std::optional<std::string> output_dir;
  std::optional<std::size_t> seed;

  bool clear_output_dir = false;
  std::uint64_t rng_seed;
  fs::path run_dir_path;
  Serializer serializer;

  bool parse_base_opt(int opt, const char *optarg);
  void print_base_args(std::ostream &out) const;
  int check_required_base_args();
};

void print_help_develop(const char *program_name);
void print_help_prune(const char *program_name);

class DevelopCLIArgs : public BaseCLIArgs {
 public:
  std::optional<std::size_t> dev_time;

  DevelopCLIArgs(int argc, char *argv[]);

  friend std::ostream &operator<<(std::ostream &out,
                                  const DevelopCLIArgs &cli_args);
};

const std::size_t DEFAULT_PRUNE_ITERS = 500;

class PruneCLIArgs : public BaseCLIArgs {
 public:
  std::size_t n_prune_iters = DEFAULT_PRUNE_ITERS;

  PruneCLIArgs(int argc, char *argv[]);

  friend std::ostream &operator<<(std::ostream &out,
                                  const PruneCLIArgs &cli_args);
};

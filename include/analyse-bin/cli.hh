#pragma once

#include <getopt.h>

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>

#include "evo-bin/cli.hh"
#include "evo/serializer.hh"

const std::string DEFAULT_ANALYSIS_OUTPUT_DIR =
    PROJECT_SOURCE_DIR "/analysis_output";

#define BASE_SHORT_OPTS_STR "a:A:R:g:o:Cp:P:t:s:"
#define BASE_LONG_OPTS                                       \
  {"agent-id", required_argument, nullptr, 'a'},             \
  {"agent-file", required_argument, nullptr, 'A'},           \
  {"run-dir", required_argument, nullptr, 'R'},              \
  {"generation", required_argument, nullptr, 'g'},           \
  {"output-dir", required_argument, nullptr, 'o'},           \
  {"clear-output_dir", no_argument, nullptr, 'C'},           \
  {"parameter-file", required_argument, nullptr, 'p'},       \
  {"overwrite-parameters", required_argument, nullptr, 'P'}, \
  {"n-threads", required_argument, nullptr, 't'},            \
  {"seed", required_argument, nullptr, 's'}

#define BASE_OPTIONS_HELP                                                     \
  "  -a, --agent-id <AGENT_ID>\n"                                             \
  "  -A, --agent-file <AGENT_FILE>\n"                                         \
  "  -R, --run-dir <RUN_DIR>\n"                                               \
  "  -g, --generation <GENERATION>\n"                                         \
  "  -o, --output-dir <OUTPUT_DIR>\n"                                         \
  "  -C, --clear-output-dir Clear the output directory before writing files " \
  "to it\n"                                                                   \
  "  -p, --parameter-file <PARAMETER_FILE>\n"                                 \
  "  -P, --overwrite-parameters <PARAMETERS_JSON_PATCH>\n"                    \
  "  -t, --n-threads <N_THREADS> [default: "                                  \
      << DEFAULT_N_THREADS                                                    \
      << "]\n"                                                                \
  "  -s, --seed <SEED>\n"

namespace fs = std::filesystem;

enum class AnalysisType { Develop, Jacobian, Prune, MutationNeighbourhood };

class BaseCLIArgs {
 public:
  std::optional<std::int64_t> agent_id;
  std::optional<std::string> agent_file;
  std::optional<std::string> run_dir;
  std::optional<std::size_t> generation;
  std::optional<std::string> parameter_file;
  std::optional<json> overwrite_parameters_json;
  std::optional<std::string> output_dir;
  std::size_t n_threads{DEFAULT_N_THREADS};
  std::optional<std::size_t> seed;

  bool clear_output_dir = false;
  std::uint64_t rng_seed;
  fs::path run_dir_path;
  Serializer serializer;

  bool parse_base_opt(int opt, const char *optarg);
  void print_base_args(std::ostream &out) const;
  std::string generate_agent_filename_stem(const std::string filename_prefix) const;
  int check_required_base_args();
};

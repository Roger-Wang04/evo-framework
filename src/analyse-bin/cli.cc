#include <getopt.h>
#include <iostream>
#include <loguru.hpp>
#include <sstream>

#include "evo/rng.hh"
#include "analyse-bin/cli.hh"

#define BASE_SHORT_OPTS_STR "a:R:g:o:Cp:s:"
#define BASE_LONG_OPTS                                 \
  {"agent-id", required_argument, nullptr, 'a'},       \
  {"run-dir", required_argument, nullptr, 'R'},        \
  {"generation", required_argument, nullptr, 'g'},     \
  {"output-dir", required_argument, nullptr, 'o'},     \
  {"clear-output_dir", no_argument, nullptr, 'C'},     \
  {"parameter-file", required_argument, nullptr, 'p'}, \
  {"seed", required_argument, nullptr, 's'}
#define BASE_OPTIONS_HELP                                                     \
  "  -a, --agent-id <AGENT_ID>\n"                                             \
  "  -R, --run-dir <RUN_DIR>\n"                                               \
  "  -g, --generation <GENERATION>\n"                                         \
  "  -o, --output-dir <OUTPUT_DIR>\n"                                         \
  "  -C, --clear-output-dir Clear the output directory before writing files " \
  "to it\n"                                                                   \
  "  -p, --parameter-file <PARAMETER_FILE>\n"                                 \
  "  -s, --seed <SEED>\n"

bool BaseCLIArgs::parse_base_opt(int opt, const char *optarg) {
  switch (opt) {
    case 'a': {  // -a or --agent-id
      std::istringstream iss = std::istringstream(optarg);
      std::int64_t _agent_id;
      iss >> _agent_id;

      if (iss.fail()) {
        std::cerr << "Invalid agent_id '" << optarg << "'\n";
        exit(1);
      }

      this->agent_id = _agent_id;
      return true;
    }

    case 'R':  // -R or --run-dir
      this->run_dir = optarg;
      return true;

    case 'g': {  // -g or --generation
      std::istringstream iss = std::istringstream(optarg);
      std::uint64_t _generation;
      iss >> _generation;

      if (iss.fail()) {
        std::cerr << "Invalid generation number '" << optarg << "'\n";
        exit(1);
      }

      this->generation = _generation;
      return true;
    }

    case 'C':
      this->clear_output_dir = true;
      return true;

    case 'p':  // -p or --parameter-file
      this->parameter_file = optarg;
      return true;

    case 'o':  // -o or --output-dir
      this->output_dir = optarg;
      return true;

    case 's': {  // -s or --seed
      std::istringstream iss = std::istringstream(optarg);
      std::uint64_t _seed;
      iss >> _seed;

      if (iss.fail()) {
        std::cerr << "Invalid seed number '" << optarg << "'\n";
        exit(1);
      }

      this->seed = _seed;
      return true;
    }
  }

  return false;
}

int BaseCLIArgs::check_required_base_args() {
  if (!this->agent_id) {
    std::cerr << "Agent id (-a, --agent-id) argument is required\n";
    return -1;
  }

  if (!this->run_dir) {
    std::cerr << "Run directory (-R, --run-dir) argument is required\n";
    return -1;
  }

  this->run_dir_path = fs::path(*this->run_dir);

  if (!fs::is_directory(this->run_dir_path)) {
    std::cerr << "Directory '" << this->run_dir_path << "' not found.\n";
    return -1;
  }

  if (!this->output_dir) {
    // No output dir provided, generate one based on the run directory provided
    const auto run_name = this->run_dir_path.filename();
    this->serializer = Serializer(fs::path("./analysis" / run_name));
  } else {
    this->serializer = Serializer(fs::path(*this->output_dir));
  }

  std::cout << "Using " << this->serializer.output_dir
            << " as output directory\n";

  if (this->clear_output_dir) {
    LOG_S(INFO) << "Clearing output directory " << this->serializer.output_dir;
    fs::remove_all(this->serializer.output_dir);
  }

  // Will create the directory if it doesn't, and do nothing if it does
  fs::create_directories(this->serializer.output_dir);

  // Get user seed if passed, otherwise use current UNIX timestamp as seed
  this->rng_seed = rng::get_user_seed_or_use_unix_time(this->seed);

  return 0;
}

template <class T>
void print_optional(std::ostream &os, const std::optional<T> &opt) {
  if (opt) {
    os << *opt;
  } else {
    os << "none";
  }
}

void BaseCLIArgs::print_base_args(std::ostream &out) const {
  out << "agent_id: ";
  print_optional(out, this->agent_id);
  out << '\n';

  out << "parameter_file: ";
  print_optional(out, this->parameter_file);
  out << '\n';

  out << "output_dir: ";
  print_optional(out, this->output_dir);
  out << '\n';

  out << "run_dir: ";
  print_optional(out, this->run_dir);
  out << '\n';

  out << "clear_output_dir: " << this->clear_output_dir << '\n';

  out << "seed: " << this->rng_seed << '\n';
}

// Develop CLI args
DevelopCLIArgs::DevelopCLIArgs(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "t:h";
  static struct option long_opts[] = {
      {"dev-time", no_argument, nullptr, 't'},
      {"help", no_argument, nullptr, 'h'},
      BASE_LONG_OPTS,
      {nullptr, no_argument, nullptr, 0},
  };

  while (true) {
    const auto opt = getopt_long(argc, argv, short_opts, long_opts, nullptr);

    if (opt == -1) {
      break;
    }

    if (this->parse_base_opt(opt, optarg)) {
      // flag was parsed by base, continue to next opt
      continue;
    }

    switch (opt) {
      case 't': {  // -t or --dev-time
        std::istringstream iss = std::istringstream(optarg);
        std::size_t _dev_time;
        iss >> _dev_time;

        if (iss.fail()) {
          std::cerr << "Invalid development time '" << optarg << "'\n";
          exit(1);
        }

        this->dev_time = _dev_time;

        break;
      }

      case 'h':  // -h or --help
      case '?':  // Unrecognized option
      default:
        print_help_develop(argv[0]);
        break;
    }
  }
}

void print_help_develop(const char *program_name) {
  std::cerr << "Usage: " << program_name << " develop [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -t, --dev-time <N_DEV_TIME_STEPS>\n"
               "  -h, --help   Print help\n" BASE_OPTIONS_HELP;
  exit(1);
}

std::ostream &operator<<(std::ostream &out, const DevelopCLIArgs &cli_args) {
  cli_args.print_base_args(out);

  // develop specific args go here
  out << "dev_time: ";
  print_optional(out, cli_args.dev_time);
  out << '\n';

  return out;
}

// Prune CLI args
PruneCLIArgs::PruneCLIArgs(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "i:h";
  static struct option long_opts[] = {
      {"prune-iters", required_argument, nullptr, 'i'},
      {"help", no_argument, nullptr, 'h'},
      BASE_LONG_OPTS,
      {nullptr, no_argument, nullptr, 0},
  };

  while (true) {
    const auto opt = getopt_long(argc, argv, short_opts, long_opts, nullptr);

    if (opt == -1) {
      break;
    }

    if (this->parse_base_opt(opt, optarg)) {
      // flag was parsed by base, continue to next opt
      continue;
    }

    switch (opt) {
      case 'i': {  // -i or --prune-iters
        std::istringstream iss = std::istringstream(optarg);
        iss >> this->n_prune_iters;

        if (iss.fail()) {
          std::cerr << "Invalid number of prune iterations '" << optarg
                    << "'\n";
          exit(1);
        }

        break;
      }

      case 'h':  // -h or --help
      case '?':  // Unrecognized option
      default:
        print_help_prune(argv[0]);
        break;
    }
  }
}

void print_help_prune(const char *program_name) {
  std::cerr << "Usage: " << program_name << " prune [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -i, --prune-iters <N_ITERS> [default: "
            << DEFAULT_PRUNE_ITERS
            << "]\n"
               "  -h, --help   Print help\n" BASE_OPTIONS_HELP;
  exit(1);
}

std::ostream &operator<<(std::ostream &out, const PruneCLIArgs &cli_args) {
  cli_args.print_base_args(out);

  out << "prune_iters: " << cli_args.n_prune_iters << '\n';

  return out;
}

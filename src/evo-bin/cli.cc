#include "evo-bin/cli.hh"

#include <getopt.h>

#include <filesystem>
#include <iostream>
#include <sstream>

namespace fs = std::filesystem;

void print_help(const char *program_name);
template <class T>
std::optional<T> parse_optional_integral(const char *optarg);

CLIArgs::CLIArgs(int argc, char *argv[]) {
  const char *const short_opts = "p:P:Co:n:R:t:s:g:I:h";
  static struct option long_opts[] = {
      {"parameter-file", required_argument, nullptr, 'p'},
      {"overwrite-parameters", required_argument, nullptr, 'P'},
      {"overwrite-output-dir", no_argument, nullptr, 'C'},
      {"output-dir", required_argument, nullptr, 'o'},
      {"run-name", required_argument, nullptr, 'n'},
      {"recover-run", required_argument, nullptr, 'R'},
      {"n-threads", required_argument, nullptr, 't'},
      {"seed", required_argument, nullptr, 's'},
      {"n-generations", required_argument, nullptr, 'g'},
      {"init-population-file", required_argument, nullptr, 'I'},
      {"help", no_argument, nullptr, 'h'},
      {nullptr, no_argument, nullptr, 0},
  };

  while (true) {
    const auto opt = getopt_long(argc, argv, short_opts, long_opts, nullptr);

    if (opt == -1) {
      break;
    }

    std::istringstream iss;

    switch (opt) {
      case 'p':  // -p or --parameter-file
        this->parameter_file = optarg;
        break;

      case 'P':  // -P or --overwrite-parameters
        this->overwrite_parameters_json = json::parse(std::string(optarg));
        break;

      case 'o':  // -o or --output-dir
        this->output_dir = optarg;
        break;

      case 'C':  // -C or --overwrite-output-dir
        this->overwrite_output_dir = true;
        break;

      case 'n':  // -n or --run-name
        this->run_name = optarg;
        break;

      case 'R':  // -R or --recover-run
        this->recover_run = optarg;
        break;

      case 't':  // -t or --n-threads
        this->n_threads = parse_optional_integral<std::size_t>(optarg);
        break;

      case 's':  // -s or --seed
        this->seed = parse_optional_integral<uint64_t>(optarg);
        break;

      case 'I':  // -I or --init-population-file
        this->init_population_file = optarg;
        break;

      case 'g':  // -g or --n-generations
        this->n_generations = parse_optional_integral<uint64_t>(optarg);
        break;

      case 'h':  // -h or --help
      case '?':  // Unrecognized option
      default:
        print_help(argv[0]);
        break;
    }
  }
}

void CLIArgs::set_defaults() {
  if (!this->n_threads) {
    this->n_threads = DEFAULT_N_THREADS;
  }

  if (!this->output_dir) {
    this->output_dir = DEFAULT_OUTPUT_DIR;
  }

  if (!this->run_name) {
    this->run_name = this->generate_unique_run_name();
  }
}

[[nodiscard]] std::string CLIArgs::generate_unique_run_name() {
  std::size_t run_idx = 0;
  fs::path output_dir(*this->output_dir);

  while (true) {
    std::string run_name = "run_" + std::to_string(run_idx);

    fs::path run_path = output_dir / fs::path(run_name);

    if (!fs::exists(run_path)) {
      return run_name;
    }

    run_idx += 1;
  }

  // Unreachable
}

std::ostream &operator<<(std::ostream &out, const CLIArgs &cli_args) {
  out << "parameter_file: " << cli_args.parameter_file.value_or("none") << '\n';
  out << "output_dir: " << cli_args.output_dir.value_or("none") << '\n';
  out << "overwrite_output_dir: " << cli_args.overwrite_output_dir << '\n';
  out << "run_name: " << cli_args.run_name.value_or("none") << '\n';
  out << "recover_run: " << cli_args.recover_run.value_or("none") << '\n';

  out << "n_threads: ";
  print_optional(out, cli_args.n_threads);
  out << '\n';

  out << "seed: ";
  print_optional(out, cli_args.seed);
  out << '\n';

  out << "init_population_file: ";
  print_optional(out, cli_args.init_population_file);
  out << '\n';

  out << "n_generations: ";
  print_optional(out, cli_args.n_generations);
  out << '\n';

  out << "overwrite_parameters: "
      << cli_args.overwrite_parameters_json.value_or("none") << '\n';

  return out;
}

void print_help(const char *program_name) {
  std::cerr << "Usage: " << program_name << " [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -p, --parameter-file <PARAMETER_FILE>\n"
               "  -P, --overwrite-parameters <PARAMETERS_JSON_PATCH>\n"
               "  -C, --overwrite-output-dir\n"
               "  -o, --output-dir <OUTPUT_DIR> [default: "
            << DEFAULT_OUTPUT_DIR
            << "]\n"
               "  -n, --run-name <RUN_NAME>\n"
               "  -R, --recover-run <RUN_DIR>\n"
               "  -t, --n-threads <N_THREADS> [default: "
            << DEFAULT_N_THREADS
            << "]\n"
               "  -s, --seed <SEED>\n"
               "  -I, --init-population-file <POPULATION_FILE>\n"
               "  -g, --n-generations <N_GENERATIONS>\n"
               "  -h, --help   Print help\n";
  exit(1);
}

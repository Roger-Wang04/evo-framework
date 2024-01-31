#include <getopt.h>
#include <iostream>
#include <sstream>

#include "evo-bin/cli.hh"

const std::string DEFAULT_OUTPUT_DIR = "./results";
const std::size_t DEFAULT_N_THREADS = 1;

void print_help(int argc, char *argv[]);

CLIArgs::CLIArgs(int argc, char *argv[]) {
  const char* const short_opts = "p:o:n:R:t:s:h";
  static struct option long_opts[] = {
      {"parameter-file", required_argument, nullptr, 'p'},
      {"output-dir", required_argument, nullptr, 'o'},
      {"run-name", required_argument, nullptr, 'n'},
      {"recover-run", required_argument, nullptr, 'R'},
      {"n-threads", required_argument, nullptr, 't'},
      {"seed", required_argument, nullptr, 's'},
      {"help", no_argument, nullptr, 'h'},
      {nullptr, no_argument, nullptr, 0},
  };

  this->output_dir = DEFAULT_OUTPUT_DIR;
  this->n_threads = DEFAULT_N_THREADS;

  while (true) {
    const auto opt = getopt_long(argc, argv, short_opts, long_opts, nullptr);

    if (opt == -1) {
      break;
    }

    std::istringstream iss;

    switch (opt) {
      case 'p': // -p or --parameter-file
        this->parameter_file = optarg;
        break;

      case 'o': // -o or --output-dir
        this->output_dir = optarg;
        break;

      case 'n': // -n or --run-name
        this->run_name = optarg;
        break;

      case 'R': // -R or --recover-run
        this->recover_run = optarg;
        break;

      case 't': // -t or --n-threads
        iss = std::istringstream(optarg);
        std::size_t _n_threads;
        iss >> _n_threads;

        if (iss.fail()) {
          std::cerr << "Invalid n_threads '" << optarg << "'\n";
          exit(1);
        }

        this->n_threads = _n_threads;
        break;

      case 's': // -s or --seed
        iss = std::istringstream(optarg);
        std::uint64_t _seed;
        iss >> _seed;

        if (iss.fail()) {
          std::cerr << "Invalid seed number '" << optarg << "'\n";
          exit(1);
        }

        this->seed = _seed;
        break;

      case 'h': // -h or --help
      case '?': // Unrecognized option
      default:
        print_help(argc, argv);
        break;
    }
  }
}

template<class T>
void print_optional(std::ostream& os, std::optional<T> const& opt)
{
  if (opt.has_value()) {
    os << *opt;
  } else {
    os << "none";
  }
}

std::ostream& operator<<(std::ostream &out, const CLIArgs &cli_args) {
  out << "  parameter_file: ";
  print_optional(out, cli_args.parameter_file);
  out << '\n';

  out << "  output_dir: " << cli_args.output_dir;
  out << '\n';

  out << "  run_name: ";
  print_optional(out, cli_args.run_name);
  out << '\n';

  out << "  recover_run: ";
  print_optional(out, cli_args.recover_run);
  out << '\n';

  out << "  n_threads: " << cli_args.n_threads;
  out << '\n';

  out << "  seed: ";
  print_optional(out, cli_args.seed);
  out << '\n';

  return out;
}

void print_help(int argc, char *argv[]) {
  std::cerr << "Usage: " << argv[0] << " [OPTIONS]" << "\n"
    "\n"
    "Options:\n"
    "  -p, --parameter-file <PARAMETER_FILE>\n"
    "  -o, --output-dir <OUTPUT_DIR> [default: " << DEFAULT_OUTPUT_DIR << "]\n"
    "  -n, --run-name <RUN_NAME>\n"
    "  -R, --recover-run <RUN_DIR>\n"
    "  -t, --n-threads <N_THREADS> [default: " << DEFAULT_N_THREADS << "]\n"
    "  -s, --seed <SEED>\n"
    "  -h, --help   Print help\n";
  exit(1);
}

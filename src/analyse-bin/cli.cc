#include "analyse-bin/cli.hh"

#include <iostream>
#include <loguru.hpp>

#include "evo-bin/cli.hh"
#include "evo/rng.hh"

bool BaseCLIArgs::parse_base_opt(int opt, const char *optarg) {
  switch (opt) {
    case 'a':  // -a or --agent-id
      agent_id = parse_optional_integral<std::int64_t>(optarg);
      return true;

    case 'A':  // -A or --agent-file
      agent_file = optarg;
      return true;

    case 'R':  // -R or --run-dir
      run_dir = optarg;
      return true;

    case 'g':  // -g or --generation
      generation = parse_optional_integral<std::uint64_t>(optarg);
      return true;

    case 'C':
      clear_output_dir = true;
      return true;

    case 'p':  // -p or --parameter-file
      parameter_file = optarg;
      return true;

    case 'P':  // -P or --overwrite-parameters
      overwrite_parameters_json = json::parse(std::string(optarg));
      return true;

    case 'o':  // -o or --output-dir
      output_dir = optarg;
      return true;

    case 't':  // -t or --n-threads
      n_threads = *parse_optional_integral<std::size_t>(optarg);
      return true;

    case 's':  // -s or --seed
      seed = parse_optional_integral<std::uint64_t>(optarg);
      return true;
  }

  return false;
}

int BaseCLIArgs::check_required_base_args() {
  if (!agent_id && !agent_file) {
    std::cerr << "Agent id (-a, --agent-id) or agent file (-A, --agent-file)"
                 " argument is required\n";
    return -1;
  }

  if (agent_id && agent_file) {
    std::cerr << "Only one of agent id (-a, --agent-id) and agent file"
                 "(-A, --agent-file) argument is allowed at the same time\n";
    return -1;
  }

  if (!run_dir) {
    std::cerr << "Run directory (-R, --run-dir) argument is required\n";
    return -1;
  }

  run_dir_path = fs::path(*run_dir);

  if (!fs::is_directory(run_dir_path)) {
    std::cerr << "Directory '" << run_dir_path << "' not found.\n";
    return -1;
  }

  if (!output_dir) {
    // No output dir provided, generate one based on the run directory provided
    const auto run_name = run_dir_path.filename();
    serializer = Serializer(fs::path(DEFAULT_ANALYSIS_OUTPUT_DIR / run_name));
  } else {
    serializer = Serializer(fs::path(*output_dir));
  }

  std::cout << "Using " << serializer.output_dir << " as output directory\n";

  if (clear_output_dir) {
    LOG_S(INFO) << "Clearing output directory " << serializer.output_dir;
    fs::remove_all(serializer.output_dir);
  }

  // Will create the directory if it doesn't, and do nothing if it does
  fs::create_directories(serializer.output_dir);

  // Get user seed if passed, otherwise use current UNIX timestamp as seed
  rng_seed = rng::get_user_seed_or_use_unix_time(seed);

  return 0;
}

std::string BaseCLIArgs::generate_agent_filename_stem(
    const std::string filename_prefix) const {
  if (agent_file) {
    fs::path agent_file_path(*agent_file);
    return filename_prefix + "_" + std::string(agent_file_path.stem());
  } else {
    return filename_prefix + "_" + std::to_string(*agent_id);
  }
}

void BaseCLIArgs::print_base_args(std::ostream &out) const {
  out << "agent_id: " << agent_id.value_or(-1) << '\n';
  out << "agent_file: " << agent_file.value_or("none") << '\n';
  out << "parameter_file: " << parameter_file.value_or("none") << '\n';
  out << "overwrite_parameters_json: " << overwrite_parameters_json.value_or("none")
      << '\n';
  out << "output_dir: " << output_dir.value_or("none") << '\n';
  out << "run_dir: " << run_dir.value_or("none") << '\n';
  out << "clear_output_dir: " << clear_output_dir << '\n';
  out << "n_threads: " << n_threads << '\n';
  out << "seed: " << rng_seed << '\n';
}

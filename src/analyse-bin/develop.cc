#include "analyse-bin/develop.hh"
#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/cli.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/phenotypes/petal.hh"

void print_help_develop(const char *program_name);

DevelopCLIArgs::DevelopCLIArgs(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "t:F:h";
  static struct option long_opts[] = {
    {"dev-time", required_argument, nullptr, 't'},
    {"sample-frequency", required_argument, nullptr, 'F'},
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
      case 't':  // -t or --dev-time
        this->dev_time = parse_optional_integral<std::size_t>(optarg);
        break;

      case 'f':  // -f or --sample-frequency
        this->sample_frequency = *parse_optional_integral<std::size_t>(optarg);
        break;

      case 'h':  // -h or --help
      case '?':  // Unrecognized option
      default:
        print_help_develop(argv[0]);
        break;
    }
  }
}

std::ostream &operator<<(std::ostream &out, const DevelopCLIArgs &cli_args) {
  cli_args.print_base_args(out);

  // develop specific args go here
  out << "dev_time: ";
  print_optional(out, cli_args.dev_time);
  out << '\n';

  out << "sample_frequency: " << cli_args.sample_frequency << '\n';

  return out;
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void develop_agent(Agent<G, PetalPhenotype> &agent, const Parameters &params,
                   const DevelopCLIArgs &cli_args);

template <class G>
  requires gpm::GPM<G, NoopPhenotype<G>>
void develop_agent(Agent<G, NoopPhenotype<G>> &, const Parameters &,
                   const DevelopCLIArgs &) {}

void develop_analysis(int argc, char *argv[]) {
  DevelopCLIArgs cli_args(argc, argv);
  int ok = cli_args.check_required_base_args();
  if (ok == -1) {
    std::cout << '\n';
    print_help_develop(argv[0]);
    exit(-1);
  }

  std::cout << "Develop analysis args:\n";
  std::cout << "----------------------------------\n";
  std::cout << cli_args;
  std::cout << "----------------------------------\n";

  Serializer run_dir_serializer = Serializer(*cli_args.run_dir);

  auto [gen, agent] = find_agent_or_exit<Genotype, Phenotype>(
      run_dir_serializer, *cli_args.agent_id, cli_args.generation);

  LOG_S(INFO) << "Found agent " << agent.id << " in generation " << gen;

  Parameters params = load_parameters(run_dir_serializer, cli_args);

  develop_agent(agent, params, cli_args);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void develop_agent(Agent<G, PetalPhenotype> &agent, const Parameters &params,
                   const DevelopCLIArgs &cli_args) {
  std::size_t dev_time = params.n_dev_steps;
  if (cli_args.dev_time) {
    dev_time = *cli_args.dev_time;
  }

  std::size_t morphology_id = agent.phenotype.morphology_id;

  agent.phenotype.reset(agent.genotype, params);
  agent.phenotype.set_morphology(morphology_id, params);

  auto &phenotype = agent.phenotype;

  // Set up development requirements
  PetalPhenotype::Solver solver;
  phenotype.configure_solver(solver);

  Eigen::MatrixXd b(params.n_dev_cells, phenotype.diffusing_gene_ids.size());

  // (time, phenotype) tuple saved at every timestep
  std::vector<std::tuple<std::size_t, json>> samples;

  // And develop
  phenotype.set_initial_gene_states(params);

  for (std::size_t i = 0; i <= dev_time; i++) {
    if (i % cli_args.sample_frequency == 0) {
      samples.push_back({i, phenotype.json_verbose()});
    }

    phenotype.intracellular_dynamics(params);
    phenotype.diffusion(params, b, solver);
  }

  json result;
  result["agent"] = agent;
  result["samples"] = samples;

  // Save sampled time points to file
  std::string develop_filename =
      "development_" + std::to_string(agent.id) + ".json";
  cli_args.serializer.persist_json_in_dir(develop_filename, result);
}

void print_help_develop(const char *program_name) {
  std::cerr << "Usage: " << program_name << " develop [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -t, --dev-time <N_DEV_TIME_STEPS>\n"
               "  -F, --sample-frequency <SAMPLE_FREQUENCY> [default: "
            << DEFAULT_SAMPLE_FREQUENCY
            << "]\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

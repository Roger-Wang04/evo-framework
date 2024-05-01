#include "analyse-bin/develop.hh"

#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/cli.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/phenotypes/petal.hh"

void print_help_develop(const char *program_name);

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void develop_agent(Agent<G, PetalPhenotype> &agent, const Parameters &params,
                   const DevelopCLIArgs &cli_args);
template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void develop_agent_all_morphologies(Agent<G, PetalPhenotype> &agent,
                                    const Parameters &params,
                                    const DevelopCLIArgs &cli_args);

template <class G>
  requires gpm::GPM<G, NoopPhenotype<G>>
void develop_agent(Agent<G, NoopPhenotype<G>> &, const Parameters &,
                   const DevelopCLIArgs &) {}
template <class G>
  requires gpm::GPM<G, NoopPhenotype<G>>
void develop_agent_all_morphologies(Agent<G, NoopPhenotype<G>> &,
                                    const Parameters &,
                                    const DevelopCLIArgs &) {}

DevelopCLIArgs::DevelopCLIArgs(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "T:F:MSh";
  static struct option long_opts[] = {
    {"dev-time", required_argument, nullptr, 'T'},
    {"sample-frequency", required_argument, nullptr, 'F'},
    {"all-morphologies", required_argument, nullptr, 'M'},
    {"protein-states", required_argument, nullptr, 'S'},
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
      case 'T':  // -T or --dev-time
        this->dev_time = parse_optional_integral<std::size_t>(optarg);
        break;

      case 'F':  // -F or --sample-frequency
        this->sample_frequency = *parse_optional_integral<std::size_t>(optarg);
        break;

      case 'M':  // -M or --all-morphologies
        this->all_morphologies = true;
        break;

      case 'S':  // -S or --protein-states
        this->all_morphologies_protein_states = true;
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
  out << "all_morphologies: " << cli_args.all_morphologies << '\n';

  return out;
}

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

  Parameters params = load_parameters(run_dir_serializer, cli_args);
  Phenotype::pre_run(params);

  Agent<Genotype, Phenotype> agent =
      load_agent<Genotype, Phenotype>(run_dir_serializer, cli_args);

  // Set up thread pool and RNGs
  std::uint64_t rng_seed = rng::get_user_seed_or_use_unix_time(cli_args.seed);
  thread_pool::init_thread_pool_and_rngs(cli_args.n_threads, rng_seed, params);

  if (cli_args.all_morphologies) {
    develop_agent_all_morphologies(agent, params, cli_args);
  } else {
    develop_agent(agent, params, cli_args);
  }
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

  // Copy agent and determine its fitness before manually developing and saving
  // protein states
  auto agent_copy = agent;
  agent_copy.phenotype.determine_fitness(params, thread_pool::thread_rng);

  // Then develop the original agent manually. We don't bother with fitness as
  // we we got that through calling `determine_fitness` on a copy of agent above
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

#ifdef USE_STOCHASTIC_DIFF
    phenotype.intracellular_dynamics_stoch(params, thread_pool::thread_rng);
#else
    phenotype.intracellular_dynamics(params);
#endif

    phenotype.diffusion(params, b, solver);
  }

  // Copy fitness and bullseye_proportions over from copied agent that we
  // called `determine_fitness` on. These variables get set in
  // `determine_fitness`, and this way we avoid duplicating that code here at
  // the cost of developing the agent twice.
  phenotype.bullseye_proportions = agent_copy.phenotype.bullseye_proportions;
  phenotype.fitness = agent_copy.phenotype.fitness;

  json result;
  result["agent"] = agent;
  result["samples"] = samples;

  // Save sampled time points to file
  std::string develop_filename =
      cli_args.generate_agent_filename_stem("development") + ".json";
  cli_args.serializer.persist_json_in_dir(develop_filename, result);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void develop_agent_all_morphologies(Agent<G, PetalPhenotype> &agent,
                                    const Parameters &params,
                                    const DevelopCLIArgs &cli_args) {
  // Set up thread pool and RNGs
  std::uint64_t rng_seed = rng::get_user_seed_or_use_unix_time(cli_args.seed);
  thread_pool::init_thread_pool_and_rngs(cli_args.n_threads, rng_seed, params);

  BS::multi_future<json> futures = thread_pool::pool.submit_sequence(
      std::size_t{0}, params.n_morphologies, [&](std::size_t morphology_id) {
        auto agent_copy = agent;  // Copy agent

        agent_copy.phenotype =
            PetalPhenotype(agent_copy.genotype, params, thread_pool::thread_rng);
        agent_copy.phenotype.set_morphology(morphology_id, params);
        agent_copy.phenotype.determine_fitness(params, thread_pool::thread_rng);

        json measures;
        measures["fitness"] = agent_copy.phenotype.fitness;
        measures["ry"] = std::get<1>(agent_copy.phenotype.bullseye_proportions);

        if (cli_args.all_morphologies_protein_states) {
          measures["protein_states"] = agent_copy.phenotype.protein_states;
        }

        return measures;
      });

  std::vector<json> morphologies_measures = futures.get();

  json result;
  result["agent"] = agent;
  result["morphologies_measures"] = morphologies_measures;

  // Save morphologies fitnesses
  std::string develop_filename = [&]() {
    if (cli_args.all_morphologies_protein_states) {
      return cli_args.generate_agent_filename_stem("morphology_protein_states") + ".json";
    } else {
      return cli_args.generate_agent_filename_stem("morphology_fitnesses") + ".json";
    }
  }();
  cli_args.serializer.persist_json_in_dir(develop_filename, result);
}

void print_help_develop(const char *program_name) {
  std::cerr << "Usage: " << program_name << " develop [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -T, --dev-time <N_DEV_TIME_STEPS>\n"
               "  -F, --sample-frequency <SAMPLE_FREQUENCY> [default: "
            << DEFAULT_SAMPLE_FREQUENCY
            << "]\n"
               "  -M, --all-morphologies\n"
               "  -S, --protein-states\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

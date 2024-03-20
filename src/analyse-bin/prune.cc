#include "analyse-bin/prune.hh"

#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/cli.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/phenotypes/petal.hh"

void init_rngs(const PruneCLIArgs &cli_args);
void print_help_prune(const char *program_name);

PruneCLIArgs::PruneCLIArgs(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "i:h";
  static struct option long_opts[] = {
    {"fitness-frac", required_argument, nullptr, 'f'},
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
      case 'f':  // -i or --prune-iters
        this->fitness_frac = *parse_optional_integral<double>(optarg);
        break;

      case 'h':  // -h or --help
      case '?':  // Unrecognized option
      default:
        print_help_prune(argv[0]);
        break;
    }
  }
}

std::ostream &operator<<(std::ostream &out, const PruneCLIArgs &cli_args) {
  cli_args.print_base_args(out);

  out << "fitness_frac: " << cli_args.fitness_frac << '\n';

  return out;
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
void prune_agent(Agent<G, PetalPhenotype> &agent, const Parameters &params,
                   const PruneCLIArgs &cli_args);
template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
double evaluate_avg_morphologies(Agent<G, PetalPhenotype> &agent,
                                   const Parameters &params);

void prune_analysis(int argc, char *argv[]) {
  PruneCLIArgs cli_args(argc, argv);
  int ok = cli_args.check_required_base_args();
  if (ok == -1) {
    std::cout << '\n';
    print_help_prune(argv[0]);
    exit(-1);
  }

  std::cout << "Prune analysis args:\n";
  std::cout << "----------------------------------\n";
  std::cout << cli_args;
  std::cout << "----------------------------------\n";

  Serializer run_dir_serializer = Serializer(*cli_args.run_dir);

  auto [gen, agent] = find_agent_or_exit<Genotype, Phenotype>(
      run_dir_serializer, *cli_args.agent_id, cli_args.generation);

  LOG_S(INFO) << "Found agent " << agent.id << " in generation " << gen;
  LOG_S(INFO) << "Agent: " << ((json)agent).dump(1);

  Parameters params = load_parameters(run_dir_serializer, cli_args);

  prune_agent(agent, params, cli_args);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
void prune_agent(Agent<G, PetalPhenotype> &agent, const Parameters &params,
                 const PruneCLIArgs &cli_args) {
  LOG_S(INFO) << "Original fitness: " << agent.phenotype.fitness;
  LOG_S(INFO) << "Original genotype length: " << agent.genotype.length;

  const double fitness_thresh = agent.phenotype.fitness * cli_args.fitness_frac;
  LOG_S(INFO) << "Fitness prune threshold: " << fitness_thresh
              << " (fitness frac: " << cli_args.fitness_frac << ")";

  // Set up thread pool and RNGs
  std::uint64_t rng_seed = rng::get_user_seed_or_use_unix_time(cli_args.seed);
  init_thread_pool_and_rngs(cli_args.n_threads, rng_seed);

  while (true) {
    auto prunes = agent.genotype.get_all_prunes();

    BS::multi_future<double> futures = pool.submit_sequence(
      std::size_t{0}, prunes.size(), [&](const std::size_t i) {
        const auto &prune = prunes[i];

        auto pruned_agent = agent;  // Copy agent
        pruned_agent.genotype.apply_prune(prune);  // Apply the prune

        return evaluate_avg_morphologies(pruned_agent, params);
      }
    );
    std::vector<double> prune_fitnesses = futures.get();
  }
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
double evaluate_avg_morphologies(Agent<G, PetalPhenotype> &agent,
                                   const Parameters &params) {
  const std::size_t n_morphologies = 5;
  double sum_fitness = 0.0;

  for (std::size_t r = 0; r < n_morphologies; r++) {
    // This constructor assigns a random morphology
    agent.phenotype = PetalPhenotype(agent.genotype, params, thread_rng);
    agent.phenotype.determine_fitness(params);

    sum_fitness += agent.phenotype.fitness;
  }

  return sum_fitness / (double)n_morphologies;
}

void print_help_prune(const char *program_name) {
  std::cerr << "Usage: " << program_name << " prune [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -f, --fitness-frac <FRAC> [default: "
            << DEFAULT_FITNESS_FRAC
            << "]\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

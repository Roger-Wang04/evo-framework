#include "analyse-bin/prune.hh"

#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/cli.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/phenotypes/petal.hh"

void init_rngs(const PruneCLIArgs &cli_args);
void print_help_prune(const char *program_name);

template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
void prune_agent(Agent<G, PetalPhenotype> &agent, const Parameters &params,
                 const PruneCLIArgs &cli_args);
template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
double evaluate_single_morphology(Agent<G, PetalPhenotype> &agent,
                                  const Parameters &params,
                                  std::size_t morphology_id);
template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
double evaluate_avg_morphologies(Agent<G, PetalPhenotype> &agent,
                                 std::size_t n_sample_morphologies,
                                 const Parameters &params);

PruneCLIArgs::PruneCLIArgs(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "f:rN:h";
  static struct option long_opts[] = {
      {"fitness-frac", required_argument, nullptr, 'f'},
      {"rand-prune", no_argument, nullptr, 'r'},
      {"n-morphologies", required_argument, nullptr, 'N'},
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
      case 'f':  // -f or --fitness-frac
        this->fitness_frac = *parse_optional_integral<double>(optarg);
        break;

      case 'r':  // -r or --rand-prune
        this->rand_prune = true;
        break;

      case 'N':  // -N or --n-morphologies
        this->n_sample_morphologies = parse_optional_integral<std::size_t>(optarg);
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

  out << "rand_prune: " << cli_args.rand_prune << '\n';

  out << "n_morphologies: ";
  print_optional(out, cli_args.n_sample_morphologies);
  out << '\n';

  return out;
}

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

  Parameters params = load_parameters(run_dir_serializer, cli_args);
  Phenotype::pre_run(params);

  Agent<Genotype, PetalPhenotype> agent =
      load_agent<Genotype, Phenotype>(run_dir_serializer, cli_args);

  // Set up thread pool and RNGs
  std::uint64_t rng_seed = rng::get_user_seed_or_use_unix_time(cli_args.seed);
  thread_pool::init_thread_pool_and_rngs(cli_args.n_threads, rng_seed, params);

  prune_agent(agent, params, cli_args);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
void prune_agent(Agent<G, PetalPhenotype> &agent, const Parameters &params,
                 const PruneCLIArgs &cli_args) {
  LOG_S(INFO) << "Original fitness: " << agent.phenotype.fitness;
  const std::size_t genotype_size_before = agent.genotype.length;

  const double fitness_thresh = agent.phenotype.fitness * cli_args.fitness_frac;
  LOG_S(INFO) << "Fitness prune threshold: " << fitness_thresh
              << " (fitness frac: " << cli_args.fitness_frac << ")";

  const std::size_t morphology_id = agent.phenotype.morphology_id;

  while (true) {
    auto prunes = agent.genotype.get_all_prunes();

    if (cli_args.rand_prune) {
      std::shuffle(prunes.begin(), prunes.end(), thread_pool::thread_rng);
    }

    LOG_S(INFO) << prunes.size() << " possible prunes";

    if (prunes.empty()) {
      break;
    }

    BS::multi_future<double> futures = thread_pool::pool.submit_sequence(
        std::size_t{0}, prunes.size(), [&](std::size_t i) {
          const auto &prune = prunes[i];

          auto pruned_agent = agent;                 // Copy agent
          pruned_agent.genotype.apply_prune(prune);  // Apply the prune

          if (auto n_morphologies = cli_args.n_sample_morphologies) {
            return evaluate_avg_morphologies(pruned_agent, *n_morphologies, params);
          } else {
            return evaluate_single_morphology(pruned_agent, params, morphology_id);
          }
        });
    std::vector<double> prune_fitnesses = futures.get();

    if (cli_args.rand_prune) {
      bool have_prune = false;

      // Pick one random possible prune
      for (std::size_t i = 0; i < prune_fitnesses.size(); i++) {
        if (prune_fitnesses[i] >= fitness_thresh) {
          LOG_S(INFO) << "Rand fitness prune: " << prune_fitnesses[i];

          agent.genotype.apply_prune(prunes[i]);
          agent.phenotype.fitness = prune_fitnesses[i];

          have_prune = true;
          break;
        }
      }

      if (!have_prune) {
        // No prunes left above fitness threshold, done pruning
        break;
      }
    } else {
      // Pick the prune which keeps max fitness

      // Find the prune which keeps the maximum fitness
      std::size_t max_fitness_idx = std::distance(
          prune_fitnesses.cbegin(),
          std::max_element(prune_fitnesses.cbegin(), prune_fitnesses.cend()));

      LOG_S(INFO) << "Max fitness prune: " << prune_fitnesses[max_fitness_idx];

      const double max_fitness = prune_fitnesses[max_fitness_idx];
      if (max_fitness < fitness_thresh) {
        // If the prune which keeps maximum fitness is under the threshold, we are
        // done with pruning, as no improvements can be made anymore without
        // dipping below the fitness threshold
        break;
      }

      agent.genotype.apply_prune(prunes[max_fitness_idx]);
      agent.phenotype.fitness = max_fitness;
    }
  }

  if (cli_args.n_sample_morphologies) {
    // Calculate and save the fitness on the single original morphology, not the
    // average fitness returned by `evaluate_avg_morphologies`
    const double single_morph_fitness =
        evaluate_single_morphology(agent, params, morphology_id);
    agent.phenotype.fitness = single_morph_fitness;
  }

  LOG_S(INFO) << "Original genotype length: " << genotype_size_before;
  LOG_S(INFO) << "Genotype length after pruning: " << agent.genotype.length;
  LOG_S(INFO) << "Fitness after pruning: " << agent.phenotype.fitness;

  // Save pruned agent to file
  std::string pruned_filename = [&]() {
    if (auto n_morphologies = cli_args.n_sample_morphologies) {
      return "pruned_morph" + std::to_string(*n_morphologies) + "_" +
             std::to_string(agent.id) + ".json";
    } else {
      return "pruned_" + std::to_string(agent.id) + ".json";
    }
  }();
  cli_args.serializer.persist_json_in_dir(pruned_filename, agent);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
double evaluate_single_morphology(Agent<G, PetalPhenotype> &agent,
                                  const Parameters &params,
                                  std::size_t morphology_id) {
  agent.phenotype = PetalPhenotype(agent.genotype, params, thread_pool::thread_rng);
  agent.phenotype.set_morphology(morphology_id, params);
  agent.phenotype.determine_fitness(params, thread_pool::thread_rng);

  return agent.phenotype.fitness;
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype> && gpm::PrunableGenotype<G>
double evaluate_avg_morphologies(Agent<G, PetalPhenotype> &agent,
                                 std::size_t n_sample_morphologies,
                                 const Parameters &params) {
  double sum_fitness = 0.0;

  // Generate `n_morphologies` random morphology ids without repetition
  std::vector<std::size_t> morphology_ids(params.n_morphologies);
  std::iota(morphology_ids.begin(), morphology_ids.end(), 0);
  std::shuffle(morphology_ids.begin(), morphology_ids.end(),
               thread_pool::thread_rng);

  // Develop and calculate fitness for `n_morphologies` different morphologies
  for (std::size_t r = 0; r < n_sample_morphologies; r++) {
    agent.phenotype =
        PetalPhenotype(agent.genotype, params, thread_pool::thread_rng);
    // This constructor assigns a random morphology, overwrite with our non-repeating
    // random morphology id
    agent.phenotype.set_morphology(morphology_ids[r], params);
    agent.phenotype.determine_fitness(params, thread_pool::thread_rng);

    sum_fitness += agent.phenotype.fitness;
  }

  return sum_fitness / (double)n_sample_morphologies;
}

void print_help_prune(const char *program_name) {
  std::cerr << "Usage: " << program_name << " prune [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -f, --fitness-frac <FRAC> [default: "
            << DEFAULT_FITNESS_FRAC
            << "]\n"
               "  -r, --rand-prune\n"
               "  -N, --n-morphologies <N_MORPHOLOGIES>\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

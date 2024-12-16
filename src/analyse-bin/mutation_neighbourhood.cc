#include "analyse-bin/mutation_neighbourhood.hh"

#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/cli.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/phenotypes/petal.hh"

void print_help_mutation_neighbourhood(const char *program_name);

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void mutation_neighbourhood(Agent<G, PetalPhenotype> &agent,
                            const Parameters &params,
                            const MutationNeighbourhoodCLI &cli_args);

MutationNeighbourhoodCLI::MutationNeighbourhoodCLI(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "MS:h";
  static struct option long_opts[] = {
      {"fixed-morphology", no_argument, nullptr, 'M'},
      {"mutation-samples", required_argument, nullptr, 'S'},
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
      case 'M':  // -M or --fixed-morphology
        this->fixed_morphology = true;
        break;

      case 'S':  // -S or --mutation-samples
        this->mutation_samples = *parse_optional_integral<std::size_t>(optarg);
        break;

      case 'h':  // -h or --help
      case '?':  // Unrecognized option
      default:
        print_help_mutation_neighbourhood(argv[0]);
        break;
    }
  }
}

std::ostream &operator<<(std::ostream &out,
                         const MutationNeighbourhoodCLI &cli_args) {
  cli_args.print_base_args(out);

  out << "mutation_samples: " << cli_args.mutation_samples << '\n';
  out << "fixed_morphology: " << cli_args.fixed_morphology << '\n';

  return out;
}

void mutation_neighbourhood_analysis(int argc, char *argv[]) {
  MutationNeighbourhoodCLI cli_args(argc, argv);
  int ok = cli_args.check_required_base_args();
  if (ok == -1) {
    std::cout << '\n';
    print_help_mutation_neighbourhood(argv[0]);
    exit(-1);
  }

  std::cout << "Mutation neighbourhood analysis args:\n";
  std::cout << "----------------------------------\n";
  std::cout << cli_args;
  std::cout << "----------------------------------\n";

  Serializer run_dir_serializer = Serializer(*cli_args.run_dir);

  Parameters params = load_parameters(run_dir_serializer, cli_args);
  Phenotype::pre_run(params);

  Agent<Genotype, PetalPhenotype> agent =
      load_agent<Genotype, PetalPhenotype>(run_dir_serializer, cli_args);

  // Set up thread pool and RNGs
  std::uint64_t rng_seed = rng::get_user_seed_or_use_unix_time(cli_args.seed);
  thread_pool::init_thread_pool_and_rngs(cli_args.n_threads, rng_seed, params);

  mutation_neighbourhood(agent, params, cli_args);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void mutation_neighbourhood(Agent<G, PetalPhenotype> &agent,
                            const Parameters &params,
                            const MutationNeighbourhoodCLI &cli_args) {
  const std::size_t morphology_id = agent.phenotype.morphology_id;

  BS::multi_future<double> futures = thread_pool::pool.submit_sequence(
      std::size_t{0}, cli_args.mutation_samples, [&](std::size_t) {
        auto agent_copy = agent;  // Copy agent

        agent_copy.genotype.mutate(params, thread_pool::thread_rng);

        agent_copy.phenotype =
            PetalPhenotype(agent_copy.genotype, params, thread_pool::thread_rng);

        if (cli_args.fixed_morphology) {
          // Evaluate mutated genome on the same morphology as the given agent
          // if the fixed morphology flag is given
          agent_copy.phenotype.set_morphology(morphology_id, params);
        }

        agent_copy.phenotype.determine_fitness(params, thread_pool::thread_rng);

        return agent_copy.phenotype.fitness;
      });

  std::vector<double> mutation_fitnesses = futures.get();

  json result;
  result["agent"] = agent;
  result["mutation_fitnesses"] = mutation_fitnesses;

  // Save mutation fitness distribution to file
  std::string results_filename_stem = cli_args.fixed_morphology
                                          ? "mutation_neighbourhood_fixed"
                                          : "mutation_neighbourhood";
  std::string results_filename =
      cli_args.generate_agent_filename_stem(results_filename_stem) + ".json";

  cli_args.serializer.persist_json_in_dir(results_filename, result);
}

void print_help_mutation_neighbourhood(const char *program_name) {
  std::cerr << "Usage: " << program_name << " mutation_neighbourhood [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -M, --fixed-morphology\n"
               "  -S, --mutation-samples <N_SAMPLES> [default: "
            << DEFAULT_MUTATION_SAMPLES
            << "]\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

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
  const char *const short_opts = BASE_SHORT_OPTS_STR "h";
  static struct option long_opts[] = {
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

    // switch (opt) {
    // }
  }
}

std::ostream &operator<<(std::ostream &out,
                         const MutationNeighbourhoodCLI &cli_args) {
  cli_args.print_base_args(out);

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

  Agent<Genotype, PetalPhenotype> agent =
      load_agent<Genotype, PetalPhenotype>(run_dir_serializer, cli_args);

  Parameters params = load_parameters(run_dir_serializer, cli_args);

  mutation_neighbourhood(agent, params, cli_args);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void mutation_neighbourhood(Agent<G, PetalPhenotype> &agent,
                            const Parameters &params,
                            const MutationNeighbourhoodCLI &cli_args) {
  // Set up thread pool and RNGs
  std::uint64_t rng_seed = rng::get_user_seed_or_use_unix_time(cli_args.seed);
  init_thread_pool_and_rngs(cli_args.n_threads, rng_seed);

  const std::size_t morphology_id = agent.phenotype.morphology_id;

  const std::size_t n_mutation_samples = 1000;

  BS::multi_future<double> futures = pool.submit_sequence(
      std::size_t{0}, n_mutation_samples, [&](std::size_t) {
        auto agent_copy = agent;  // Copy agent

        agent_copy.genotype.mutate(params, thread_rng);

        agent_copy.phenotype =
            PetalPhenotype(agent_copy.genotype, params, thread_rng);
        agent_copy.phenotype.set_morphology(morphology_id, params);
        agent_copy.phenotype.determine_fitness(params);

        return agent_copy.phenotype.fitness;
      });

  std::vector<double> mutation_fitnesses = futures.get();

  json result;
  result["fitness"] = agent.phenotype.fitness;
  result["mutation_fitnesses"] = mutation_fitnesses;

  // Save mutation fitness distribution to file
  std::string develop_filename =
      "mutation_neighbourhood_" + std::to_string(agent.id) + ".json";
  cli_args.serializer.persist_json_in_dir(develop_filename, result);
}

void print_help_mutation_neighbourhood(const char *program_name) {
  std::cerr << "Usage: " << program_name << " mutation_neighbourhood [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

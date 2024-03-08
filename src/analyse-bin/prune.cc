#include "analyse-bin/prune.hh"
#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/cli.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/phenotypes/petal.hh"

void print_help_prune(const char *program_name);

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
      case 'i':  // -i or --prune-iters
        this->n_prune_iters = *parse_optional_integral<std::size_t>(optarg);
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

  out << "prune_iters: " << cli_args.n_prune_iters << '\n';

  return out;
}

std::size_t dfs_prune(Agent<Genotype, PetalPhenotype> &agent,
                      const double original_fitness,
                      const double fitness_thresh,
                      std::vector<Genotype::Prune> &prunes,
                      std::size_t best_length, std::vector<Genotype::Prune> &pv,
                      const Parameters &params);

void prune_analysis(int argc, char *argv[]) {
  static_assert(gpm::PrunableGenotype<Genotype>);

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

  auto [gen, agent] = find_agent_or_exit<Genotype, PetalPhenotype>(
      run_dir_serializer, *cli_args.agent_id, cli_args.generation);

  LOG_S(INFO) << "Found agent " << agent.id << " in generation " << gen;
  LOG_S(INFO) << "Agent: " << ((json)agent).dump(1);

  Parameters params = load_parameters(run_dir_serializer, cli_args);

  std::size_t morphology_id = agent.phenotype.morphology_id;

  agent.phenotype.reset(agent.genotype, params);
  agent.phenotype.set_morphology(morphology_id, params);
  agent.phenotype.determine_fitness(params);

  LOG_S(INFO) << "Original fitness: " << agent.phenotype.fitness;
  LOG_S(INFO) << "Original genotype length: " << agent.genotype.length;

  // TODO: configure this fraction
  const double fitness_thresh = agent.phenotype.fitness * 0.99;
  LOG_S(INFO) << "Fitness prune threshold: " << fitness_thresh;

  auto prunes = agent.genotype.get_all_prunes();
  std::vector<Genotype::Prune> root_pv;

  std::size_t pruned_length =
      dfs_prune(agent, agent.phenotype.fitness, fitness_thresh, prunes,
                agent.genotype.length, root_pv, params);

  std::cout << pruned_length;

  LOG_S(INFO) << "Genome before prunes: " << (json)agent.genotype;

  for (const auto &prune : root_pv) {
    agent.genotype.apply_prune(prune);
  }

  LOG_S(INFO) << "Genome after prunes: " << (json)agent.genotype;
}

std::size_t dfs_prune(Agent<Genotype, PetalPhenotype> &agent,
                      const double original_fitness,
                      const double fitness_thresh,
                      std::vector<Genotype::Prune> &prunes,
                      std::size_t best_length, std::vector<Genotype::Prune> &pv,
                      const Parameters &params) {
  std::size_t current_length = agent.genotype.length;

  if (agent.phenotype.fitness < fitness_thresh) {
    // Fitness constrained not satisfied, this is the best we can do for this
    // sub-tree
    return current_length;
  }

  if (prunes.size() == 0) {
    return current_length;
  }

  for (const auto &prune : prunes) {
    std::vector<Genotype::Prune> node_pv;

    agent.genotype.apply_prune(prune);

    // Reset phenotype and re-determine fitness for pruned genome
    agent.phenotype.reset(agent.genotype, params);
    agent.phenotype.determine_fitness(params);

    LOG_S(INFO) << agent.phenotype.fitness;

    auto prunes = agent.genotype.get_all_prunes();
    std::size_t genome_length =
        dfs_prune(agent, original_fitness, fitness_thresh, prunes, best_length,
                  node_pv, params);

    if (genome_length < best_length) {
      best_length = genome_length;

      pv.clear();
      pv.push_back(prune);
      pv.insert(pv.end(), node_pv.begin(), node_pv.end());
    }

    agent.genotype.undo_prune(prune);
  }

  return best_length;
}

void print_help_prune(const char *program_name) {
  std::cerr << "Usage: " << program_name << " prune [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -i, --prune-iters <N_ITERS> [default: "
            << DEFAULT_PRUNE_ITERS
            << "]\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

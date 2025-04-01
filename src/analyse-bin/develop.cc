#include "analyse-bin/develop.hh"

#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/cli.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/phenotypes/petal.hh"
#include "evo/rng.hh"
#include "evo/thread_pool.hh"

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
void develop_agent_all_morphologies(Agent<G, NoopPhenotype<G>> &, const Parameters &,
                                    const DevelopCLIArgs &) {}

DevelopCLIArgs::DevelopCLIArgs(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "T:f:F:K:k:O:c:m:rMSh";
  static struct option long_opts[] = {
      {"dev-time", required_argument, nullptr, 'T'},
      {"output-file", required_argument, nullptr, 'f'},
      {"sample-frequency", required_argument, nullptr, 'F'},
      {"knockout-gene-idxs", required_argument, nullptr, 'k'},
      {"knockout-genes", required_argument, nullptr, 'K'},
      {"overexpress-gene", required_argument, nullptr, 'O'},
      {"overexpress-gene-conc", required_argument, nullptr, 'c'},
      {"morphology-id", required_argument, nullptr, 'm'},
      {"save-mrna", no_argument, nullptr, 'r'},
      {"all-morphologies", no_argument, nullptr, 'M'},
      {"protein-states", no_argument, nullptr, 'S'},
      {"help", no_argument, nullptr, 'h'},
      BASE_LONG_OPTS,
      {nullptr, no_argument, nullptr, 0},
  };

  while (true) {
    const auto opt = getopt_long(argc, argv, short_opts, long_opts, nullptr);

    if (opt == -1) {
      break;
    }

    if (parse_base_opt(opt, optarg)) {
      // flag was parsed by base, continue to next opt
      continue;
    }

    switch (opt) {
      case 'T':  // -T or --dev-time
        dev_time = parse_optional_integral<std::size_t>(optarg);
        break;

      case 'f':  // -f or --output-file
        output_file = optarg;
        break;

      case 'F':  // -F or --sample-frequency
        sample_frequency = *parse_optional_integral<std::size_t>(optarg);
        break;

      case 'K':  // -K or --knockout-genes
        knockout_gene_types = parse_knockout_gene_types(optarg);
        break;

      case 'k':  // -k or --knockout-gene-idxs
        knockout_gene_idxs = parse_knockout_gene_types(optarg);
        break;

      case 'O':  // -O or --overexpress-gene
        overexpress_gene_type = parse_optional_integral<std::size_t>(optarg);
        break;

      case 'c':  // -c or --overexpress-gene-conc
        overexpress_gene_conc = parse_optional_integral<double>(optarg);
        break;

      case 'm':  // -m or --morphology-id
        morphology_id = parse_optional_integral<std::size_t>(optarg);
        break;

      case 'r':  // -r or --save-mrna
        save_mrna_states = true;
        break;

      case 'M':  // -M or --all-morphologies
        all_morphologies = true;
        break;

      case 'S':  // -S or --protein-states
        all_morphologies_protein_states = true;
        break;

      case 'h':  // -h or --help
      case '?':  // Unrecognized option
      default:
        print_help_develop(argv[0]);
        break;
    }
  }
}

std::unordered_set<std::size_t> DevelopCLIArgs::parse_knockout_gene_types(
    const std::string &optarg) const {
  const std::string delim = ",";
  std::unordered_set<std::size_t> knockout_genes;

  std::size_t start = 0;
  std::size_t end;

  while ((end = optarg.find(delim, start)) != std::string::npos) {
    std::string gene_id_str = optarg.substr(start, end - start);
    std::istringstream iss = std::istringstream(gene_id_str);
    std::size_t gene_id{};

    iss >> gene_id;

    if (iss.fail()) {
      std::cerr << "Invalid gene id '" << optarg << "'\n";
      exit(1);
    }

    knockout_genes.insert(gene_id);

    start = end + delim.length();
  }

  // Get the last remaining substring
  std::string gene_id_str = optarg.substr(start);
  std::istringstream iss = std::istringstream(gene_id_str);
  std::size_t gene_id{};

  iss >> gene_id;

  if (iss.fail()) {
    std::cerr << "Invalid gene id '" << optarg << "'\n";
    exit(1);
  }

  knockout_genes.insert(gene_id);

  return knockout_genes;
}

const std::string DevelopCLIArgs::get_morphology_id_filename_suffix() const {
  std::stringstream suffix;

  if (const auto id = morphology_id) {
    suffix << "_morphid";

    suffix << "" + std::to_string(*id);
  }

  return suffix.str();
}

const std::string DevelopCLIArgs::get_knockout_filename_suffix() const {
  std::stringstream suffix;

  if (const auto ko_gene_types = knockout_gene_types) {
    // Sort the gene types list
    std::vector<std::size_t> ordered(ko_gene_types->begin(), ko_gene_types->end());
    std::sort(ordered.begin(), ordered.end(), std::less<>());

    suffix << "_ko";

    for (const auto gene_type : ordered) {
      suffix << "_" + std::to_string(gene_type);
    }
  }

  if (const auto ko_gene_idxs = knockout_gene_idxs) {
    // Sort the gene types list
    std::vector<std::size_t> ordered(ko_gene_idxs->begin(), ko_gene_idxs->end());
    std::sort(ordered.begin(), ordered.end(), std::less<>());

    suffix << "_koidxs";

    for (const auto gene_type : ordered) {
      suffix << "_" + std::to_string(gene_type);
    }
  }

  return suffix.str();
}

const std::string DevelopCLIArgs::get_overexpress_filename_suffix() const {
  if (auto gene_type = overexpress_gene_type) {
    std::stringstream suffix;

    suffix << "_oe" << "_" << *gene_type << "_" << *overexpress_gene_conc;

    return suffix.str();
  } else {
    return "";
  }
}

void knockout_genes(
    LinearGenome &genotype,
    const std::optional<std::unordered_set<std::size_t>> &knockout_gene_types,
    const std::optional<std::unordered_set<std::size_t>> &knockout_gene_idxs) {
  std::vector<std::size_t> deleted_gene_idxs;

  bool check_gene_type = knockout_gene_types.has_value();
  bool check_gene_idx = knockout_gene_idxs.has_value();

  for (std::size_t i = 0; i < genotype.chromosome.size(); i++) {
    auto &gene = genotype.chromosome[i];

    if ((check_gene_type &&
         (knockout_gene_types->find(gene.id) != knockout_gene_types->end())) ||
        (check_gene_idx &&
         (knockout_gene_idxs->find(i) != knockout_gene_idxs->end()))) {
      deleted_gene_idxs.push_back(i);
    }
  }

  // Sort genes in descending order for deletion
  std::sort(deleted_gene_idxs.begin(), deleted_gene_idxs.end(), std::greater<>());

  genotype.mutate_gene_delete(deleted_gene_idxs, true);
}

void overexpress_genes(PetalPhenotype &phenotype, std::size_t overexpress_gene_type,
                       double overexpress_gene_conc,
                       [[maybe_unused]] rng::RNG &rng,
                       const Parameters &params) {
  for (std::size_t i = 0; i < phenotype.mrna_states.size(); i++) {
    std::size_t gene_type = phenotype.gene_types[i];

    if (gene_type == overexpress_gene_type) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
#ifdef USE_STOCHASTIC_DIFF
        static thread_local std::normal_distribution<double> oe_normal(
            0.0, std::sqrt(overexpress_gene_conc));

        const double r = oe_normal(rng);
        phenotype.mrna_states[i][n] = overexpress_gene_conc + r;
#else
        phenotype.mrna_states[i][n] = overexpress_gene_conc;
#endif
      }
    }
  }
}

std::ostream &operator<<(std::ostream &out, const DevelopCLIArgs &cli_args) {
  cli_args.print_base_args(out);

  // develop specific args go here
  out << "dev_time: ";
  print_optional(out, cli_args.dev_time);
  out << '\n';

  out << "output_file: ";
  print_optional(out, cli_args.output_file);
  out << '\n';

  out << "sample_frequency: " << cli_args.sample_frequency << '\n';
  out << "knockout_genes: ";
  if (auto ko_gene_types = cli_args.knockout_gene_types) {
    for (const auto gene_type : *ko_gene_types) {
      out << gene_type << " ";
    }
  }
  out << '\n';

  out << "knockout_gene_idxs: ";
  if (auto ko_gene_idxs = cli_args.knockout_gene_idxs) {
    for (const auto gene_idx : *ko_gene_idxs) {
      out << gene_idx << " ";
    }
  }
  out << '\n';

  out << "overexpress_gene_type: ";
  print_optional(out, cli_args.overexpress_gene_type);
  out << '\n';

  out << "overexpress_gene_conc: ";
  print_optional(out, cli_args.overexpress_gene_conc);
  out << '\n';

  out << "morphology_id: ";
  print_optional(out, cli_args.morphology_id);
  out << '\n';

  out << "save_mrna: " << cli_args.save_mrna_states << '\n';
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

  if ((cli_args.overexpress_gene_type && !cli_args.overexpress_gene_conc) ||
      (cli_args.overexpress_gene_conc && !cli_args.overexpress_gene_type)) {
    std::cerr << "Both overexpression gene type (-O) and the overexpression"
                 "concentration (-c) should be set for overexpression";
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

  // Remove knockout genes from loaded agent's genome
  auto ko_gene_types = cli_args.knockout_gene_types;
  auto ko_gene_idxs = cli_args.knockout_gene_idxs;
  if (ko_gene_types || ko_gene_idxs) {
    if (ko_gene_types) {
      LOG_S(INFO) << "Knocking out following gene types:";
      for (const auto gene_type : *ko_gene_types) {
        LOG_S(INFO) << gene_type;
      }
    }

    if (ko_gene_idxs) {
      LOG_S(INFO) << "Knocking out following gene indices:";
      for (const auto gene_idx : *ko_gene_idxs) {
        LOG_S(INFO) << gene_idx;
      }
    }

    knockout_genes(agent.genotype, cli_args.knockout_gene_types,
                   cli_args.knockout_gene_idxs);
  }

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

  bool overexpress_gene = cli_args.overexpress_gene_type.has_value();

  std::size_t morphology_id = agent.phenotype.morphology_id;
  if (cli_args.morphology_id) {
    morphology_id = *(cli_args.morphology_id);
  }

  agent.phenotype.reset(agent.genotype, params);
  agent.phenotype.set_morphology(morphology_id, params);

  // Copy agent and determine its fitness before manually developing and saving
  // protein states
  auto agent_copy = agent;
  agent_copy.phenotype.determine_fitness(params, thread_pool::thread_rng);

  // Then develop the original agent manually. We don't bother with fitness as
  // we we got that through calling `determine_fitness` on a copy of agent above
  auto &phenotype = agent.phenotype;
  phenotype.fitness = agent_copy.phenotype.fitness;
  phenotype.bullseye_proportions = agent_copy.phenotype.bullseye_proportions;

  // Set up development requirements
  PetalPhenotype::Solver solver;
  phenotype.configure_solver(solver);

  Eigen::MatrixXd b(params.n_dev_cells, phenotype.diffusing_gene_ids.size());

  // (time, phenotype) tuple saved at every timestep
  std::vector<std::tuple<std::size_t, json>> samples;

  // And develop
  phenotype.set_initial_gene_states(params, thread_pool::thread_rng);
  if (overexpress_gene) {
    overexpress_genes(phenotype, *cli_args.overexpress_gene_type,
                      *cli_args.overexpress_gene_conc, thread_pool::thread_rng, params);
  }

  for (std::size_t i = 0; i <= dev_time; i++) {
    if (i % cli_args.sample_frequency == 0) {
      json phenotype_sample = phenotype.json_verbose();

      if (cli_args.save_mrna_states) {
        phenotype_sample["mrna_states"] = phenotype.mrna_states;
      }

      samples.push_back({i, phenotype_sample});
    }

#ifdef USE_STOCHASTIC_DIFF
    phenotype.intracellular_dynamics_stoch(params, thread_pool::thread_rng);
#else
    phenotype.intracellular_dynamics(params);
#endif
    if (overexpress_gene) {
      overexpress_genes(phenotype, *cli_args.overexpress_gene_type,
                        *cli_args.overexpress_gene_conc, thread_pool::thread_rng, params);
    }

    phenotype.diffusion(params, b, solver);

    // Track bullseye size over development
    phenotype.determine_bullseye_targets(params);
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
  std::string develop_filename = [&]() {
    if (cli_args.output_file) {
      return *(cli_args.output_file);
    } else {
      return cli_args.generate_agent_filename_stem("development") +
             cli_args.get_morphology_id_filename_suffix() +
             cli_args.get_knockout_filename_suffix() +
             cli_args.get_overexpress_filename_suffix() + ".json";
    }
  }();
  cli_args.serializer.persist_json_in_dir(develop_filename, result);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void develop_agent_all_morphologies(Agent<G, PetalPhenotype> &agent,
                                    const Parameters &params,
                                    const DevelopCLIArgs &cli_args) {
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
    if (cli_args.output_file) {
      return *(cli_args.output_file);
    } else if (cli_args.all_morphologies_protein_states) {
      return cli_args.generate_agent_filename_stem("morphology_protein_states") +
             cli_args.get_knockout_filename_suffix() + ".json";
    } else {
      return cli_args.generate_agent_filename_stem("morphology_fitnesses") +
             cli_args.get_knockout_filename_suffix() + ".json";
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
               "  -f, --output-file <FILE>\n"
               "  -F, --sample-frequency <SAMPLE_FREQUENCY> [default: "
            << DEFAULT_SAMPLE_FREQUENCY
            << "]\n"
               "  -K, --knockout-genes\n"
               "  -k, --knockout-gene-idxs\n"
               "  -O, --overexpress-gene\n"
               "  -c, --overexpress-gene-conc\n"
               "  -m, --morphology-id <ID>\n"
               "  -r, --save-mrna\n"
               "  -M, --all-morphologies\n"
               "  -S, --protein-states\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

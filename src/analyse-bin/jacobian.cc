#include "analyse-bin/jacobian.hh"

#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/cli.hh"
#include "evo/gpm.hh"
#include "evo/gpm_config.hh"  // Genotype and Phenotype to use are configured here
#include "evo/math.hh"
#include "evo/phenotypes/petal.hh"

using PetalSparseJacobian = std::vector<
    std::tuple<std::size_t, std::size_t, std::size_t, std::size_t, double>>;

using PetalSensitivityJacobian =
    std::vector<std::vector<std::vector<std::vector<double>>>>;
using PetalTotalSensitivityJacobian = std::vector<std::vector<std::vector<double>>>;

void print_help_jacobian(const char *program_name);

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void develop_jacobian_agent(Agent<G, PetalPhenotype> &agent,
                            const Parameters &params,
                            const JacobianCLIArgs &cli_args);
PetalSparseJacobian jacobian(const PetalPhenotype &, const Parameters &);
PetalSparseJacobian jacobian_sensitivity(const PetalPhenotype &,
                                         PetalSparseJacobian &, const Parameters &);
PetalPhenotype::CellsConcentrations filter_dt_mrnas(const PetalPhenotype &,
                                                    const Parameters &);

template <class G>
  requires gpm::GPM<G, NoopPhenotype<G>>
void develop_jacobian_agent(Agent<G, NoopPhenotype<G>> &, const Parameters &,
                            const JacobianCLIArgs &) {}

JacobianCLIArgs::JacobianCLIArgs(int argc, char *argv[]) {
  const char *const short_opts = BASE_SHORT_OPTS_STR "T:f:F:m:Snh";
  static struct option long_opts[] = {
      {"dev-time", required_argument, nullptr, 'T'},
      {"output-file", required_argument, nullptr, 'f'},
      {"sample-frequency", required_argument, nullptr, 'F'},
      {"morphology-id", required_argument, nullptr, 'm'},
      {"sensivity-jac", no_argument, nullptr, 'S'},
      {"normalise-jac", no_argument, nullptr, 'n'},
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

      case 'm':  // -m or --morphology-id
        morphology_id = parse_optional_integral<std::size_t>(optarg);
        break;

      case 'S':  // -S or --sensitivity-jac
        sensitivity_jac = true;
        break;

      case 'n':  // -n or --normalise-jac
        normalised_jac = true;
        break;

      case 'h':  // -h or --help
      case '?':  // Unrecognized option
      default:
        print_help_jacobian(argv[0]);
        break;
    }
  }
}

const std::string JacobianCLIArgs::get_morphology_id_filename_suffix() const {
  std::stringstream suffix;

  if (const auto id = morphology_id) {
    suffix << "_morphid";

    suffix << "" + std::to_string(*id);
  }

  return suffix.str();
}

const std::string JacobianCLIArgs::get_sensitivity_jac_filename_suffix() const {
  std::stringstream suffix;

  if (sensitivity_jac) {
    suffix << "_sensitivity";
  }

  if (normalised_jac) {
    suffix << "_normalised";
  }

  return suffix.str();
}

std::ostream &operator<<(std::ostream &out, const JacobianCLIArgs &cli_args) {
  cli_args.print_base_args(out);

  // develop specific args go here
  out << "dev_time: ";
  print_optional(out, cli_args.dev_time);
  out << '\n';

  out << "output_file: ";
  print_optional(out, cli_args.output_file);
  out << '\n';

  out << "sample_frequency: " << cli_args.sample_frequency << '\n';

  out << "morphology_id: ";
  print_optional(out, cli_args.morphology_id);
  out << '\n';

  out << "sensitivity_jac: " << cli_args.sensitivity_jac << '\n';

  out << "normalised_jac: " << cli_args.normalised_jac << '\n';

  return out;
}

void jacobian_analysis(int argc, char *argv[]) {
  JacobianCLIArgs cli_args(argc, argv);
  int ok = cli_args.check_required_base_args();
  if (ok == -1) {
    std::cout << '\n';
    print_help_jacobian(argv[0]);
    exit(-1);
  }

  std::cout << "Jacobian analysis args:\n";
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

  develop_jacobian_agent(agent, params, cli_args);
}

template <class G>
  requires gpm::GPM<G, PetalPhenotype>
void develop_jacobian_agent(Agent<G, PetalPhenotype> &agent,
                            const Parameters &params,
                            const JacobianCLIArgs &cli_args) {
  std::size_t dev_time = params.n_dev_steps;
  if (cli_args.dev_time) {
    dev_time = *cli_args.dev_time;
  }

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

  // Jacobian state used if sensivity Jacobian is used
  PetalSensitivityJacobian sensitivity_jac(
      params.n_dev_cells,
      std::vector<std::vector<std::vector<double>>>(
          phenotype.mrna_states.size(),
          std::vector<std::vector<double>>(
              params.n_gene_types, std::vector<double>(params.n_dev_cells, 0.0))));

  // And develop
  phenotype.set_initial_gene_states(params, thread_pool::thread_rng);

  for (std::size_t i = 0; i <= dev_time; i++) {
    if (i % cli_args.sample_frequency == 0) {
      json phenotype_sample;

      phenotype_sample["dmrna_dt"] = filter_dt_mrnas(phenotype, params);
      phenotype_sample["dev"] = phenotype.json_verbose();
      if (cli_args.sensitivity_jac) {
        phenotype_sample["sensitivity_jac"] =
            jacobian_sensitivity(phenotype, sensitivity_jac, params, cli_args.normalised_jac);
      } else {
        phenotype_sample["jac"] = jacobian(phenotype, params);
      }

      samples.push_back({i, phenotype_sample});
    }

#ifdef USE_STOCHASTIC_DIFF
    phenotype.intracellular_dynamics_stoch(params, thread_pool::thread_rng);
#else
    phenotype.intracellular_dynamics(params);
#endif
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
  result["jac_samples"] = samples;

  // Save sampled time points to file
  std::string develop_filename = [&]() {
    if (cli_args.output_file) {
      return *(cli_args.output_file);
    } else {
      return cli_args.generate_agent_filename_stem("jacobian") +
             cli_args.get_sensitivity_jac_filename_suffix() +
             cli_args.get_morphology_id_filename_suffix() + ".json";
    }
  }();
  cli_args.serializer.persist_json_in_dir(develop_filename, result);
}

[[nodiscard]] double hill_dx(double x, double K2) {
  double d = K2 + x * x;
  double d2 = d * d;
  return 2.0 * K2 * x / d2;
}

[[nodiscard]] double heaviside(double x) {
  if (x < 0.0) {
    return 0.0;
  } else if (x == 0.0) {
    return 0.5;
  } else {
    return 1.0;
  }
}

[[nodiscard]] double mrna_dt_transcr(const PetalPhenotype &phenotype,
                                     const Parameters &params, std::size_t gene_i,
                                     std::size_t g_n, std::size_t tfbs_offset) {
  const std::size_t n_tfbs = phenotype.genes_n_tfbs[gene_i];
  double transcr = 0.0;

  for (std::size_t tfbs_i = tfbs_offset; tfbs_i < tfbs_offset + n_tfbs; tfbs_i++) {
    const std::size_t tfbs_type = phenotype.tfbs_types[tfbs_i];
    const double weight = phenotype.tfbs_weights[tfbs_i];
    const double binding_affinity2 = phenotype.tfbs_binding_affinities2[tfbs_i];

    if (tfbs_type >= params.n_gene_types) {
      // signalling gene type
      const double corr_tfbs_type =
          tfbs_type + params.n_diff_gene_types - params.n_gene_types;

      double S = 0.0;
      for (const auto &nb : phenotype.morphology.interaction_list[g_n]) {
        const double from_protein_conc =
            phenotype.protein_states[corr_tfbs_type][nb.cell_id];
        S += nb.interaction_strength * from_protein_conc;
      }
      S /= phenotype.morphology.cells[g_n].area;

      transcr += weight * math::hill(S * S, binding_affinity2);
    } else {
      const double from_protein_conc = phenotype.protein_states[tfbs_type][g_n];
      transcr += weight * math::hill(from_protein_conc * from_protein_conc,
                                     binding_affinity2);
    }
  }

  return transcr;
}

[[nodiscard]] double dmrna_dt_dp(const PetalPhenotype &phenotype,
                                 const Parameters &params, std::size_t gene_i,
                                 std::size_t g_n, std::size_t k, std::size_t p_n,
                                 double transcr, std::size_t tfbs_offset) {
  if (transcr < 0.0) {
    return 0.0;
  }

  const std::size_t gene_type = phenotype.gene_types[gene_i];

  if (gene_type == params.constitutive_gene_type &&
      phenotype.morphology.cells[g_n].is_constitutive == 1) {
    return 0.0;
  }

  const std::size_t n_tfbs = phenotype.genes_n_tfbs[gene_i];
  double dtranscr_dp = 0.0;

  for (std::size_t tfbs_i = tfbs_offset; tfbs_i < tfbs_offset + n_tfbs; tfbs_i++) {
    const std::size_t tfbs_type = phenotype.tfbs_types[tfbs_i];
    const double weight = phenotype.tfbs_weights[tfbs_i];
    const double binding_affinity2 = phenotype.tfbs_binding_affinities2[tfbs_i];

    if (tfbs_type >= params.n_gene_types) {
      // signalling gene type
      const double corr_tfbs_type =
          tfbs_type + params.n_diff_gene_types - params.n_gene_types;

      if (corr_tfbs_type == k) {
        const double cell_area = phenotype.morphology.cells[g_n].area;
        double S = 0.0;
        double a = 0.0;
        for (const auto &nb : phenotype.morphology.interaction_list[g_n]) {
          if (nb.cell_id == p_n) {
            a = nb.interaction_strength / cell_area;
          }

          S += nb.interaction_strength / cell_area *
               phenotype.protein_states[corr_tfbs_type][nb.cell_id];
        }

        dtranscr_dp += a * weight * hill_dx(S, binding_affinity2);
      }
    } else if (tfbs_type == k && g_n == p_n) {
      // non-signalling gene type
      const double from_protein_conc = phenotype.protein_states[tfbs_type][g_n];
      dtranscr_dp += weight * hill_dx(from_protein_conc, binding_affinity2);
    }
  }

  const double T = std::max(0.0, transcr);
  const double gene_max_expr = phenotype.genes_max_exprs[gene_i];

  return gene_max_expr * hill_dx(T, 1) * heaviside(transcr) * dtranscr_dp;
}

[[nodiscard]] double dmrna_dt_dg(const PetalPhenotype &phenotype,
                                 std::size_t gene_i) {
  return -phenotype.genes_decay_rates[gene_i];
}

[[nodiscard]] PetalSparseJacobian jacobian(const PetalPhenotype &phenotype,
                                           const Parameters &params) {
  const std::size_t n_genes = phenotype.mrna_states.size();

  PetalSparseJacobian jac;

  for (std::size_t g_n = 0; g_n < params.n_dev_cells; g_n++) {
    std::size_t tfbs_offset = 0;

    for (std::size_t gene_i = 0; gene_i < n_genes; gene_i++) {
      double gene_i_transcr_n =
          mrna_dt_transcr(phenotype, params, gene_i, g_n, tfbs_offset);

      for (std::size_t k = 0; k < params.n_gene_types; k++) {
        for (std::size_t p_n = 0; p_n < params.n_dev_cells; p_n++) {
          double grad = dmrna_dt_dp(phenotype, params, gene_i, g_n, k, p_n,
                                    gene_i_transcr_n, tfbs_offset);

          if (grad != 0.0) {
            jac.emplace_back(g_n, gene_i, k, p_n, grad);
          }
        }
      }

      const std::size_t gene_n_tfbs = phenotype.genes_n_tfbs[gene_i];
      tfbs_offset += gene_n_tfbs;
    }
  }

  return jac;
}

[[nodiscard]] PetalSparseJacobian jacobian_sensitivity(
    const PetalPhenotype &phenotype, PetalSensitivityJacobian &sensitivity_jac,
    const Parameters &params, bool normalise) {
  const std::size_t n_genes = phenotype.mrna_states.size();

  PetalSparseJacobian jac;

  for (std::size_t g_n = 0; g_n < params.n_dev_cells; g_n++) {
    std::size_t tfbs_offset = 0;

    for (std::size_t gene_i = 0; gene_i < n_genes; gene_i++) {
      double gene_i_transcr_n =
          mrna_dt_transcr(phenotype, params, gene_i, g_n, tfbs_offset);
      double mrna_dg = dmrna_dt_dg(phenotype, gene_i);

      for (std::size_t k = 0; k < params.n_gene_types; k++) {
        for (std::size_t p_n = 0; p_n < params.n_dev_cells; p_n++) {
          double mrna_dp = dmrna_dt_dp(phenotype, params, gene_i, g_n, k, p_n,
                                       gene_i_transcr_n, tfbs_offset);

          double &s = sensitivity_jac[g_n][gene_i][k][p_n];

          s += params.dt * (mrna_dg * s + mrna_dp);

          if (s != 0.0) {
            if (normalise) {
              constexpr double eps = 1e-1;
              double norm_fac = phenotype.mrna_states[gene_i][g_n] > eps
                ? phenotype.protein_states[k][g_n] / phenotype.mrna_states[gene_i][g_n]
                : 0.0;
              jac.emplace_back(g_n, gene_i, k, p_n, norm_fac * s);
            } else {
              jac.emplace_back(g_n, gene_i, k, p_n, s);
            }
          }
        }
      }

      const std::size_t gene_n_tfbs = phenotype.genes_n_tfbs[gene_i];
      tfbs_offset += gene_n_tfbs;
    }
  }

  return jac;
}

[[nodiscard]] PetalPhenotype::CellsConcentrations filter_dt_mrnas(
    const PetalPhenotype &phenotype, const Parameters &params) {
  // Set derivatives of constitutive cells to 0 for constitutive gene
  PetalPhenotype::CellsConcentrations dt_mrnas = phenotype.k1_mrnas;

  for (std::size_t gene_i = 0; gene_i < phenotype.mrna_states.size(); gene_i++) {
    const std::size_t gene_id = phenotype.gene_types[gene_i];

    if (gene_id == params.constitutive_gene_type) {
      for (const auto &[n, _] : phenotype.constitutive_cells) {
        dt_mrnas[gene_i][n] = 0.0;
      }
    }
  }

  return dt_mrnas;
}

void print_help_jacobian(const char *program_name) {
  std::cerr << "Usage: " << program_name << " jacobian [OPTIONS]"
            << "\n"
               "\n"
               "Options:\n"
               "  -T, --dev-time <N_DEV_TIME_STEPS>\n"
               "  -f, --output-file <FILE>\n"
               "  -F, --sample-frequency <SAMPLE_FREQUENCY> [default: "
            << DEFAULT_SAMPLE_FREQUENCY
            << "]\n"
               "  -S, --sensitivity-jac\n"
               "  -h, --help   Print help\n"
            << BASE_OPTIONS_HELP;
  exit(1);
}

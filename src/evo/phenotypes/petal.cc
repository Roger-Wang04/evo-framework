#include "evo/phenotypes/petal.hh"

#include <loguru.hpp>
#include <mutex>
#include <set>

#include "evo/math.hh"
#include "evo/optimise.hh"
#include "evo/parameters.hh"

void init_morphologies(const Parameters &params);
Morphology get_morphology(std::size_t id, const Parameters &params);
bool is_signalling_gene_type(std::size_t gene_type, const Parameters &params);
double substrate_mm(double S, const Parameters &params);

// Phenotype genes used in selection
constexpr static std::size_t PRIG_GENE_TYPE = 7;
constexpr static std::size_t DIG_GENE_TYPE = 8;

// The target concentration of purple and cream cells
constexpr static double EXPRESSION_TARGET_CONC = 200.0;

/**
 * @brief Collection of all morphologies. Each morphology is read once from disk
 * and saved in this cache such that it can be loaded from memory the next time
 * it is used.
 */
static std::unordered_map<std::size_t, Morphology> morphologies;
/**
 * @brief Write lock for morphologies cache. This is needed because multiple
 * threads can write to the morphologies cache at the same time.
 */
static std::mutex morphologies_write_lock;

static thread_local rng::Xoshiro256PlusPlus::simd_double_type sqrt_dt_vec;

void PetalPhenotype::pre_run(const Parameters &params) {
#ifdef USE_DIMERS
  LOG_S(INFO) << "!!!! Using dimers";
#endif
#ifdef USE_PIGMENT
  LOG_S(INFO) << "!!!! Using pigments";
#endif
#ifdef USE_STOCHASTIC_DIFF
  LOG_S(INFO) << "!!!! Using stochastic differential equations";
#endif

  // Also run pre run thread function in main thread
  PetalPhenotype::pre_run_thread(params);
}

void PetalPhenotype::pre_run_thread(const Parameters &params) {
  sqrt_dt_vec = std::sqrt(params.dt);
}

PetalPhenotype::PetalPhenotype(const Genotype &genotype, const Parameters &params,
                               rng::RNG &rng)
    : n_genes(genotype.n_genes),
      n_tfbs(genotype.n_tfbs),
      gene_type_copy_idxs(params.n_gene_types, std::vector<std::size_t>()),
      mrna_states(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      protein_states(params.n_gene_types,
                     std::vector<double>(params.n_dev_cells, 0.0)),

      protein_states_k(params.n_gene_types + params.n_signal_gene_types,
                       std::vector<double>(params.n_dev_cells, 0.0)),
      k1_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      k1_proteins(params.n_gene_types, std::vector<double>(params.n_dev_cells, 0.0)),
      k2_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      k2_proteins(params.n_gene_types, std::vector<double>(params.n_dev_cells, 0.0))
#ifdef USE_STOCHASTIC_DIFF
      ,
      G1_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      G1_proteins(params.n_gene_types, std::vector<double>(params.n_dev_cells, 0.0)),
      G2_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      G2_proteins(params.n_gene_types, std::vector<double>(params.n_dev_cells, 0.0)),
      Ws_mrna(std::vector<std::vector<double>>(
          genotype.n_genes, std::vector<double>(params.n_dev_cells * 2, 0.0))),
      Ws_protein(std::vector<std::vector<double>>(
          params.n_gene_types, std::vector<double>(params.n_dev_cells * 2, 0.0)))
#endif
#ifdef USE_PIGMENT
      ,
      antho_pigments(params.n_dev_cells, 0.0),
      flavo_pigments(params.n_dev_cells, 0.0),
      substrate(params.n_dev_cells, params.init_substrate_conc),
      antho_ES(params.n_dev_cells, 0.0),
      flavo_ES(params.n_dev_cells, 0.0),

      antho_k(params.n_dev_cells, 0.0),
      flavo_k(params.n_dev_cells, 0.0),
      substrate_k(params.n_dev_cells, 0.0),

      k1_anthos(params.n_dev_cells, 0.0),
      k1_flavos(params.n_dev_cells, 0.0),
      k1_substrate(params.n_dev_cells, 0.0),
      k2_anthos(params.n_dev_cells, 0.0),
      k2_flavos(params.n_dev_cells, 0.0),
      k2_substrate(params.n_dev_cells, 0.0)
#ifdef USE_STOCHASTIC_DIFF
      ,
      G1_anthos(params.n_dev_cells, 0.0),
      G1_flavos(params.n_dev_cells, 0.0),
      G1_substrate(params.n_dev_cells, 0.0),
      G2_anthos(params.n_dev_cells, 0.0),
      G2_flavos(params.n_dev_cells, 0.0),
      G2_substrate(params.n_dev_cells, 0.0),

      Ws_antho(params.n_dev_cells, 0.0),
      Ws_flavo(params.n_dev_cells, 0.0)
#endif
#endif
{
  // Map all genes and TFBSs to lists contiguous in memory
  map_genes_and_tfbs(genotype, params);

  // Save the diffusing genes present in genome for diffusion
  get_diffusing_gene_ids(genotype, params);

  // Assign random morphology
  std::uniform_int_distribution<std::size_t> morph_dist(0,
                                                        params.n_morphologies - 1);
  std::size_t rand_idx = morph_dist(rng);
  set_morphology(rand_idx, params);
}

void PetalPhenotype::determine_fitness(const Parameters &params,
                                       [[maybe_unused]] rng::RNG &rng) {
  set_initial_gene_states(params, rng);

  Solver solver;
  configure_solver(solver);

  Eigen::MatrixXd b(params.n_dev_cells, diffusing_gene_ids.size());

  double running_fitness = 0.0;

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
#ifdef USE_STOCHASTIC_DIFF
    intracellular_dynamics_stoch(params, rng);
#else
    intracellular_dynamics(params);
#endif

    diffusion(params, b, solver);

    // Sample fitness between time points params.n_dev_steps -
    // params.fitness_n_dev_steps, and params.n_dev_steps
    if (i > params.n_dev_steps - params.fitness_n_dev_steps) {
      // If it's the first step in which we calculate fitness, calculate the
      // morphology target
      if (i == params.n_dev_steps - params.fitness_n_dev_steps + 1) {
        determine_bullseye_targets(params);
      }

      running_fitness += current_fitness(params);
    }
  }

  fitness = running_fitness / (double)params.fitness_n_dev_steps;
}

/**
 * @brief This function initialises the mRNA states of special genes such as
 * constitutively expressed (i.e. morphogen/signal) genes and the housekeeping
 * gene (if enabled)
 *
 * @param params Parameters
 */
void PetalPhenotype::set_initial_gene_states(const Parameters &params,
                                             [[maybe_unused]] rng::RNG &rng) {
  // Set constitutively expressed genes and housekeeping gene
  for (std::size_t gene_i = 0; gene_i < mrna_states.size(); gene_i++) {
    const std::size_t gene_id = gene_types[gene_i];

    // Is the gene the constitutively expressed gene?
    if (gene_id == params.constitutive_gene_type) {
      set_constitutive_gene_states(gene_i, params);
    }

    if (params.use_housekeeping_gene) {
      // Is the gene the housekeeping gene?
      if (gene_id == params.housekeeping_gene_type) {
        for (std::size_t n = 0; n < params.n_dev_cells; n++) {
#ifdef USE_STOCHASTIC_DIFF
          static thread_local std::normal_distribution<double> housekeeping_normal(
              0.0, std::sqrt(params.housekeeping_gene_initial_conc));

          const double r = housekeeping_normal(rng);
          mrna_states[gene_i][n] = params.housekeeping_gene_initial_conc + r;
#else
          mrna_states[gene_i][n] = params.housekeeping_gene_initial_conc;
#endif
        }
      }
    }
  }
}

/**
 * @brief Return a JSON object containing the phenotype data.
 *
 * @return JSON containing the actual phenotype data (i.e. protein states across
 * cells in this phenotype's case)
 */
[[nodiscard]] json PetalPhenotype::json_verbose() const {
  json phenotype = *this;

  phenotype["protein_states"] = protein_states;
#ifdef USE_PIGMENT
  phenotype["antho_pigments"] = antho_pigments;
  phenotype["flavo_pigments"] = flavo_pigments;
  phenotype["substrate"] = substrate;
#endif

  return phenotype;
}

void PetalPhenotype::reset(const Genotype &genotype, const Parameters &params) {
  // Initialise state and integration vectors
  const std::size_t n_dev_cells = params.n_dev_cells;
  const std::size_t genotype_n_gene_types = genotype.n_genes;
  const std::size_t n_gene_types = params.n_gene_types;
  const std::size_t n_signal_gene_types = params.n_signal_gene_types;

  n_genes = genotype.n_genes;
  n_tfbs = genotype.n_tfbs;
  mrna_states = CellsConcentrations(genotype_n_gene_types,
                                    std::vector<double>(n_dev_cells, 0.0));
  protein_states =
      CellsConcentrations(n_gene_types, std::vector<double>(n_dev_cells, 0.0));

  protein_states_k = CellsConcentrations(params.n_gene_types + n_signal_gene_types,
                                         std::vector<double>(n_dev_cells, 0.0));

  k1_mrnas = CellsConcentrations(genotype_n_gene_types,
                                 std::vector<double>(n_dev_cells, 0.0));
  k1_proteins = CellsConcentrations(params.n_gene_types,
                                    std::vector<double>(n_dev_cells, 0.0));
  k2_mrnas = CellsConcentrations(genotype_n_gene_types,
                                 std::vector<double>(n_dev_cells, 0.0));
  k2_proteins = CellsConcentrations(params.n_gene_types,
                                    std::vector<double>(n_dev_cells, 0.0));

  gene_type_copy_idxs = std::vector<std::vector<std::size_t>>(
      params.n_gene_types, std::vector<std::size_t>());

#ifdef USE_PIGMENT
  antho_pigments = std::vector<double>(n_dev_cells, 0.0);
  flavo_pigments = std::vector<double>(n_dev_cells, 0.0);
  substrate = std::vector<double>(n_dev_cells, params.init_substrate_conc);
  antho_ES = std::vector<double>(n_dev_cells, 0.0);
  flavo_ES = std::vector<double>(n_dev_cells, 0.0);

  substrate_k = std::vector<double>(n_dev_cells, 0.0);
  antho_k = std::vector<double>(n_dev_cells, 0.0);
  flavo_k = std::vector<double>(n_dev_cells, 0.0);

  k1_anthos = std::vector<double>(n_dev_cells, 0.0);
  k1_flavos = std::vector<double>(n_dev_cells, 0.0);
  k1_substrate = std::vector<double>(n_dev_cells, 0.0);
  k2_anthos = std::vector<double>(n_dev_cells, 0.0);
  k2_flavos = std::vector<double>(n_dev_cells, 0.0);
  k2_substrate = std::vector<double>(n_dev_cells, 0.0);
#ifdef USE_STOCHASTIC_DIFF
  G1_anthos = std::vector<double>(n_dev_cells, 0.0);
  G1_flavos = std::vector<double>(n_dev_cells, 0.0);
  G1_substrate = std::vector<double>(n_dev_cells, 0.0);
  G2_anthos = std::vector<double>(n_dev_cells, 0.0);
  G2_flavos = std::vector<double>(n_dev_cells, 0.0);
  G2_substrate = std::vector<double>(n_dev_cells, 0.0);

  Ws_antho = std::vector<double>(n_dev_cells, 0.0);
  Ws_flavo = std::vector<double>(n_dev_cells, 0.0);
#endif
#endif

#ifdef USE_STOCHASTIC_DIFF
  G1_mrnas = CellsConcentrations(genotype_n_gene_types,
                                 std::vector<double>(n_dev_cells, 0.0));
  G1_proteins = CellsConcentrations(params.n_gene_types,
                                    std::vector<double>(n_dev_cells, 0.0));
  G2_mrnas = CellsConcentrations(genotype_n_gene_types,
                                 std::vector<double>(n_dev_cells, 0.0));
  G2_proteins = CellsConcentrations(params.n_gene_types,
                                    std::vector<double>(n_dev_cells, 0.0));
  Ws_mrna = std::vector<std::vector<double>>(
      genotype.n_genes, std::vector<double>(params.n_dev_cells * 2, 0.0)),
  Ws_protein = std::vector<std::vector<double>>(
      params.n_gene_types, std::vector<double>(params.n_dev_cells * 2, 0.0));
#endif

  // Map all genes and TFBSs to lists contiguous in memory
  map_genes_and_tfbs(genotype, params);

  // Save the diffusing genes present in genome for diffusion
  get_diffusing_gene_ids(genotype, params);
}

void PetalPhenotype::set_morphology(std::size_t id, const Parameters &params) {
  morphology_id = id;
  morphology = get_morphology(morphology_id, params);

  // Get cells which constitutively express the morphogen
  constitutive_cells.clear();

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const bool is_constitutive_cell = morphology.cells[n].is_constitutive == 1;
    const double multiplier = morphology.cells[n].mult;

    if (is_constitutive_cell) {
      constitutive_cells.push_back({n, multiplier});
    }
  }
}

void PetalPhenotype::configure_solver(Solver &solver) {
  solver.analyzePattern(morphology.diffusion_laplacians[0]);
  solver.factorize(morphology.diffusion_laplacians[0]);
}

// This function looks a bit like this
//   |
// 1 |________          _____________
//   |        \        /
//   |         \      /
//   |          \    /
//   |           \  /
// 0 |____________\/_________________
//                t
[[nodiscard]] double dist_to_target(double x, double t, double expression_target) {
  return std::min(1.0, std::abs((x - t) / expression_target));
}

[[nodiscard]] static double bullseye_fitness(
    const Morphology &morphology,
#ifdef USE_PIGMENT
    const std::vector<double> &antho_pigments,
    const std::vector<double> &flavo_pigments,
#else
    const PetalPhenotype::CellsConcentrations &protein_states,
#endif
    const Parameters &params, double r_x, double r_y) {
  double antho_fitness = 0.0;
  double flavo_fitness = 0.0;
  std::size_t n_antho_cells = 0;
  std::size_t n_flavo_cells = 0;

  const double h = params.e_x;
  const double k = params.e_y;

  const double r_x2 = r_x * r_x;
  const double r_y2 = r_y * r_y;

  // For all cells calculate how far away they are from targets
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
#ifdef USE_PIGMENT
    // Select for pigment states when pigments are enabled
    const auto antho = antho_pigments[n];
    const auto flavo = flavo_pigments[n];
#else
    // Otherwise select for protein expression states
    const auto antho = protein_states[PRIG_GENE_TYPE][n];
    const auto flavo = protein_states[DIG_GENE_TYPE][n];
#endif

    const auto &cell = morphology.cells[n];
    const double source_dist =
        (cell.x - h) * (cell.x - h) / r_x2 + (cell.y - k) * (cell.y - k) / r_y2;
    const double antho_intensity = 1.0 ? source_dist <= 1.0 : 0.0;
    const double flavo_intensity = 1.0 - antho_intensity;

    // Calculate fitness for antho of cell
    if (antho_intensity == 0.0) {
      // Expression target is zero, only apply a penalty if it is expressed
      // when it shouldn't be
      antho_fitness -= dist_to_target(antho, 0.0, EXPRESSION_TARGET_CONC);
    } else {
      // Expression target is nonzero, measure how well the gene is expressed
      // compared with the target
      antho_fitness += 1.0 - dist_to_target(antho, EXPRESSION_TARGET_CONC,
                                            EXPRESSION_TARGET_CONC);
      n_antho_cells += 1;
    }

    // Repeat for flavo target
    if (flavo_intensity == 0.0) {
      flavo_fitness -= dist_to_target(flavo, 0.0, EXPRESSION_TARGET_CONC);
    } else {
      flavo_fitness += 1.0 - dist_to_target(flavo, EXPRESSION_TARGET_CONC,
                                            EXPRESSION_TARGET_CONC);
      n_flavo_cells += 1;
    }
  }

  double score =
      0.5 * (antho_fitness / n_antho_cells + flavo_fitness / n_flavo_cells);

  return score;
}

[[nodiscard]] double PetalPhenotype::current_fitness(
    const Parameters &params) const {
  const auto &[r_x, r_y] = bullseye_proportions;

#ifdef USE_PIGMENT
  double score =
      bullseye_fitness(morphology, antho_pigments, flavo_pigments, params, r_x, r_y);
#else
  double score = bullseye_fitness(morphology, protein_states, params, r_x, r_y);
#endif

  // Apply genome size penalty
  double fitness_penalty =
      params.per_gene_penalty * n_genes + params.per_tfbs_penalty * n_tfbs;
  score -= fitness_penalty;

  return std::pow(100, score);
}

void PetalPhenotype::determine_bullseye_targets(const Parameters &params) {
  if (params.fitness_fixed_bullseye) {
    // Fixed bullseye target
    const double f_r = 0.94 * params.c_x;
    const double r_x = f_r * 1.18;
    const double r_y = f_r * 1 + params.e_r / 3.575;

    bullseye_proportions = {r_x, r_y};
  } else {
    // Flexible bullseye target, optimise r_y to maximise fitness

    // Minimum and maximum bullseye dimensions
    const double max_bullseye_radius = 78.24 - 2 * 5.0;
    const double min_bullseye_radius = params.e_r + 8.0;

#ifdef USE_PIGMENT
    std::function<double(double)> opt_f = [&](double r_y) {
      const double r_x = 1.02 * r_y;
      return -bullseye_fitness(morphology, antho_pigments, flavo_pigments, params,
                               r_x, r_y);
    };
#else
    std::function<double(double)> opt_f = [&](double r_y) {
      const double r_x = 1.02 * r_y;
      return -bullseye_fitness(morphology, protein_states, params, r_x, r_y);
    };
#endif

    const double opt_ry = optimise::minimise_scalar_bounded(
        opt_f, min_bullseye_radius, max_bullseye_radius);

    bullseye_proportions = {opt_ry * 1.02, opt_ry};
  }
}

void PetalPhenotype::diffusion(const Parameters &params, Eigen::MatrixXd &b,
                               const Solver &solver) {
  // Fill b matrix
  std::size_t d_idx = 0;
  for (const auto d : diffusing_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      b(n, d_idx) = protein_states[d][n];
    }

    d_idx++;
  }

  Eigen::MatrixXd x = solver.solve(b);

  // Copy result (x matrix) to protein states
  d_idx = 0;
  for (const auto d : diffusing_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      protein_states[d][n] = x(n, d_idx);
    }

    d_idx++;
  }
}

void PetalPhenotype::cell_cell_signalling(const Parameters &params) {
  const auto &interaction_lists = morphology.interaction_list;
  const auto &cells = morphology.cells;

  for (std::size_t d = 0; d < params.n_signal_gene_types; d++) {
    const std::size_t signal_corrected_id = params.n_diff_gene_types + d;
    const std::size_t output_idx = params.n_gene_types + d;
    auto &protein_states_k_out = protein_states_k[output_idx];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      protein_states_k_out[n] = 0.0;

      for (const auto &nb : interaction_lists[n]) {
        protein_states_k_out[n] += nb.interaction_strength *
                                   protein_states_k[signal_corrected_id][nb.cell_id];
      }

      protein_states_k_out[n] /= cells[n].area;
    }
  }
}

constexpr static double TWO_THIRDS = 2.0 / 3.0;
constexpr static double ONE_THIRD = 1.0 / 3.0;
// ----------------------------------------------
// Deterministic intracellular dynamic functions
// ----------------------------------------------

void PetalPhenotype::intracellular_dynamics(const Parameters &params) {
  // Integrate the system of mRNA, protein, and pigment equations

  // Prepare state variables for k1. For k1, the state variables are just the
  // values at this time step.
  mrna_states_k = mrna_states;
  std::copy(protein_states.cbegin(), protein_states.cend(),
            protein_states_k.begin());
  cell_cell_signalling(params);
#ifdef USE_PIGMENT
  antho_k = antho_pigments;
  flavo_k = flavo_pigments;
  substrate_k = substrate;
  check_states_pigment(params);
#endif

  // Calculate k1 values, i.e. just the derivatives at this point
  mrna_protein_rk_step(k1_mrnas, k1_proteins, params);
#ifdef USE_PIGMENT
  pigment_rk_step(k1_anthos, k1_flavos, k1_substrate, TWO_THIRDS * params.dt,
                  params);
#endif

  // Prepare state variables for sampling derivatives at point x + 2/3*dt*k1
  prepare_rk_mrna_protein_states(k1_mrnas, k1_proteins, TWO_THIRDS * params.dt,
                                 params);
#ifdef USE_PIGMENT
  prepare_rk_pigment_states(k1_anthos, k1_flavos, k1_substrate,
                            TWO_THIRDS * params.dt, params);
#endif

  // Calculate k2 values
  mrna_protein_rk_step(k2_mrnas, k2_proteins, params);
#ifdef USE_PIGMENT
  pigment_rk_step(k2_anthos, k2_flavos, k2_substrate, ONE_THIRD * params.dt, params);
#endif
  // cap_pigment_values();
  //  Next, update the state variables. We use Ralston's second-order method,
  //  which has a minimum local error bound
  //  (https://www.ams.org/journals/mcom/1962-16-080/S0025-5718-1962-0150954-0/).
  //  Its Butcher tableau is as follows:
  //    0  |  0    0
  //   2/3 | 2/3   0
  //   ---------------
  //       | 1/4  3/4
  //
  //  That is, y_{n+1} = y_n + (Δt)(1/4 * k1 + 3/4 * k2)

  // Update mRNA values
  for (std::size_t gene_i = 0; gene_i < mrna_states.size(); gene_i++) {
    const std::size_t gene_id = gene_types[gene_i];

    // No mRNA for dimer genes
    if (!Gene::is_dimer(gene_id, params)) {
      const auto &k1 = k1_mrnas[gene_i];
      const auto &k2 = k2_mrnas[gene_i];

      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        mrna_states[gene_i][n] += params.dt * (0.25 * k1[n] + 0.75 * k2[n]);
      }
    }

    // Overwrite constitutively expressed gene mRNA variables
    if (gene_id == params.constitutive_gene_type) {
      set_constitutive_gene_states(gene_i, params);
    }
  }

  // Update protein values
  for (const auto gene_id : unique_gene_ids) {
    const auto &k1 = k1_proteins[gene_id];
    const auto &k2 = k2_proteins[gene_id];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      protein_states[gene_id][n] += params.dt * (0.25 * k1[n] + 0.75 * k2[n]);
    }
  }

#ifdef USE_PIGMENT
  // update_pigment_states(params);
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    antho_pigments[n] += params.dt * (0.25 * k1_anthos[n] + 0.75 * k2_anthos[n]);
    flavo_pigments[n] += params.dt * (0.25 * k1_flavos[n] + 0.75 * k2_flavos[n]);
    substrate[n] += params.dt * (0.25 * k1_substrate[n] + 0.75 * k2_substrate[n]);
  }
  // cap_pigment_values(params);
#endif

#ifdef USE_DIMERS
  update_dimer_states(params);
#endif
}

/**
 * @brief This method prepares a copy of the current state's mRNA and protein
 * variables sampled at various increments to approximate the next values using
 * a Runge-Kutta method.
 *
 * @param mrna_ks k_ns of the mRNAs
 * @param protein_ks k_ns of the proteins
 * @param mult Multiplier of the increment
 * @param params Parameters
 */
void PetalPhenotype::prepare_rk_mrna_protein_states(
    const CellsConcentrations &mrna_ks, const CellsConcentrations &protein_ks,
    double mult, const Parameters &params) {
  for (std::size_t gene_i = 0; gene_i < mrna_ks.size(); gene_i++) {
    // No mRNA for dimer genes
    if (!Gene::is_dimer(gene_types[gene_i], params)) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        mrna_states_k[gene_i][n] =
            mrna_states[gene_i][n] + mult * mrna_ks[gene_i][n];
      }
    }
  }

  for (const auto gene_id : unique_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      protein_states_k[gene_id][n] =
          protein_states[gene_id][n] + mult * protein_ks[gene_id][n];
    }
  }

  // We also need to recalculate signal states at this new increment
  cell_cell_signalling(params);
}

void PetalPhenotype::mrna_protein_rk_step(CellsConcentrations &k_mrnas,
                                          CellsConcentrations &k_proteins,
                                          const Parameters &params) {
  std::size_t tfbs_offset = 0;

  // Calculate k_n for genes
  for (std::size_t gene_i = 0; gene_i < k_mrnas.size(); gene_i++) {
    // No mRNA for dimer genes
    if (!Gene::is_dimer(gene_types[gene_i], params)) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        k_mrnas[gene_i][n] = dmrna_dt(gene_i, n, tfbs_offset);
      }
    }

    const std::size_t gene_n_tfbs = genes_n_tfbs[gene_i];
    tfbs_offset += gene_n_tfbs;
  }

  // Calculate k_n for proteins
  for (const auto gene_id : unique_gene_ids) {
    const auto &gene_copies = gene_type_copy_idxs[gene_id];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      k_proteins[gene_id][n] = dprotein_dt(gene_id, gene_copies, n, params);
    }
  }
}

// ----------------------------------------------
// Stochastic intracellular dynamic functions
// ----------------------------------------------
//
constexpr static double ONE_FOURTH = 1.0 / 4.0;
constexpr static double THREE_FOURTHS = 3.0 / 4.0;

#ifdef USE_STOCHASTIC_DIFF
void PetalPhenotype::intracellular_dynamics_stoch(const Parameters &params,
                                                  rng::RNG &rng) {
  // Integrate the system of mRNA, protein, and pigment stochastic equations

  // Prepare state variables for k1. For k1, the state variables are just the
  // values at this time step.
  mrna_states_k = mrna_states;
  std::copy(protein_states.cbegin(), protein_states.cend(),
            protein_states_k.begin());
  cell_cell_signalling(params);
#ifdef USE_PIGMENT
  antho_k = antho_pigments;
  flavo_k = flavo_pigments;
  substrate_k = substrate;
#endif

  generate_intracellular_random_numbers(params, rng);

  // Calculate k1 values, i.e. just the derivatives at this point
  mrna_protein_rk_step_stoch(k1_mrnas, k1_proteins, G1_mrnas, G1_proteins, params);
#ifdef USE_PIGMENT
  pigment_rk_step_stoch(k1_anthos, k1_flavos, k1_substrate, G1_anthos, G1_flavos,
                        G1_substrate, params.dt, params);
#endif

  // Prepare state variables for sampling derivatives at point x + 2/3*dt*k1
  prepare_rk_mrna_protein_states_stoch(k1_mrnas, k1_proteins, G1_mrnas, G1_proteins,
                                       TWO_THIRDS, params);
#ifdef USE_PIGMENT
  prepare_rk_pigment_states_stoch(k1_anthos, k1_flavos, k1_substrate, G1_anthos,
                                  G1_flavos, G1_substrate, TWO_THIRDS, params);
#endif

  // Calculate k2 values
  mrna_protein_rk_step_stoch(k2_mrnas, k2_proteins, G2_mrnas, G2_proteins, params);
#ifdef USE_PIGMENT
  pigment_rk_step_stoch(k2_anthos, k2_flavos, k2_substrate, G2_anthos, G2_flavos,
                        G2_substrate, params.dt, params);
#endif

  // We use the same Ralston's second-order method for the SDEs as we do for
  // the ODEs. This gives us a method of strong order 1.
  //
  // Note that there are some extra terms to take care of for stochastic
  // integration. We use a second-order Runge Kutta method described in Gard's
  // "Introduction to stochastic differential equations" (section 7.3). This
  // method converges to the solution of the Stratonovich of our SDE. If wished,
  // however, it can be converted such that it converges to the Ito solution
  // instead by implementing f as f - 0.5*(∂g/∂x)g(x). In our model, this
  // correspond to adding some terms to the deterministic part of the SDEs.

  // Update mRNA values
  for (std::size_t gene_i = 0; gene_i < mrna_states.size(); gene_i++) {
    const std::size_t gene_id = gene_types[gene_i];

    // No mRNA for dimer genes
    if (!Gene::is_dimer(gene_id, params)) {
      const auto &k1 = k1_mrnas[gene_i];
      const auto &k2 = k2_mrnas[gene_i];
      const auto &G1 = G1_mrnas[gene_i];
      const auto &G2 = G2_mrnas[gene_i];

      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        mrna_states[gene_i][n] = std::abs(mrna_states[gene_i][n] +
                                          params.dt * (0.25 * k1[n] + 0.75 * k2[n]) +
                                          (0.25 * G1[n] + 0.75 * G2[n]));
      }
    }

    // Overwrite constitutively expressed gene mRNA variables
    if (gene_id == params.constitutive_gene_type) {
      set_constitutive_gene_states(gene_i, params);
    }
  }

  // Update protein values
  for (const auto gene_id : unique_gene_ids) {
    const auto &k1 = k1_proteins[gene_id];
    const auto &k2 = k2_proteins[gene_id];
    const auto &G1 = G1_proteins[gene_id];
    const auto &G2 = G2_proteins[gene_id];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      protein_states[gene_id][n] = std::abs(
          protein_states[gene_id][n] + params.dt * (0.25 * k1[n] + 0.75 * k2[n]) +
          (0.25 * G1[n] + 0.75 * G2[n]));
    }
  }

#ifdef USE_PIGMENT
  update_pigment_states_stoch(params, ONE_FOURTH, THREE_FOURTHS);
#endif

#ifdef USE_DIMERS
  update_dimer_states(params);
#endif
}

static constexpr std::size_t N_SIMD_RANDS = rng::Xoshiro256PlusPlus::N_SIMD_RANDS;

void PetalPhenotype::generate_intracellular_random_numbers(const Parameters &params,
                                                           rng::RNG &rng) {
  // Create random numbers for all mRNA and protein equations. We need two
  // random numbers per mRNA and protein equation

  // mRNA random numbers
  for (std::size_t gene_i = 0; gene_i < mrna_states.size(); gene_i++) {
    for (std::size_t n = 0, rn = 0; n < 2 * params.n_dev_cells / (N_SIMD_RANDS * 2);
         n++, rn += N_SIMD_RANDS * 2) {
      auto rands1 = rng.next_doubles_simd();
      auto rands2 = rng.next_doubles_simd();

      // This function overwrites the (uniformly distributed) rand variables
      // with the normally distributed random variables
      math::generate_wiener_random(rands1, rands2, sqrt_dt_vec);

      for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
        Ws_mrna[gene_i][rn + i] = rands1[i];
      }

      for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
        Ws_mrna[gene_i][rn + N_SIMD_RANDS + i] = rands2[i];
      }
    }
  }

  // Protein random numbers
  for (const auto gene_id : unique_gene_ids) {
    for (std::size_t n = 0, rn = 0; n < 2 * params.n_dev_cells / (N_SIMD_RANDS * 2);
         n++, rn += N_SIMD_RANDS * 2) {
      auto rands1 = rng.next_doubles_simd();
      auto rands2 = rng.next_doubles_simd();

      math::generate_wiener_random(rands1, rands2, sqrt_dt_vec);

      for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
        Ws_protein[gene_id][rn + i] = rands1[i];
      }

      for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
        Ws_protein[gene_id][rn + N_SIMD_RANDS + i] = rands2[i];
      }
    }
  }
#ifdef USE_PIGMENT
  // for pigment only 1 rnd is needed per pigment, so a pair of rnd is generated of
  // length n_dev_cells
  for (std::size_t n = 0, rn = 0; n < params.n_dev_cells / (N_SIMD_RANDS);
       n++, rn += N_SIMD_RANDS) {
    auto arands = rng.next_doubles_simd();
    auto frands = rng.next_doubles_simd();

    math::generate_wiener_random(arands, frands, sqrt_dt_vec);

    for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
      Ws_antho[rn + i] = arands[i];
      Ws_flavo[rn + i] = frands[i];
    }
  }
#endif
}

/**
 * @brief This method prepares a copy of the current state's mRNA and protein
 * variables sampled at various increments to approximate the next values using
 * a stochastic Runge-Kutta method.
 *
 * @param mrna_ks k_ns of the mRNAs
 * @param protein_ks k_ns of the proteins
 * @param mrna_Gs G_ns (stochastic part) of the mRNAs
 * @param protein_Gs G_ns (stochastic part) of the proteins
 * @param mult Multiplier of the increment
 * @param params Parameters
 */
void PetalPhenotype::prepare_rk_mrna_protein_states_stoch(
    const CellsConcentrations &mrna_ks, const CellsConcentrations &protein_ks,
    const CellsConcentrations &mrna_Gs, const CellsConcentrations &protein_Gs,
    double mult, const Parameters &params) {
  for (std::size_t gene_i = 0; gene_i < mrna_ks.size(); gene_i++) {
    // No mRNA for dimer genes
    if (!Gene::is_dimer(gene_types[gene_i], params)) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        mrna_states_k[gene_i][n] =
            std::abs(mrna_states[gene_i][n] +
                     mult * (mrna_ks[gene_i][n] * params.dt + mrna_Gs[gene_i][n]));
      }
    }
  }

  for (const auto gene_id : unique_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      protein_states_k[gene_id][n] = std::abs(
          protein_states[gene_id][n] +
          mult * (protein_ks[gene_id][n] * params.dt + protein_Gs[gene_id][n]));
    }
  }

  // We also need to recalculate signal states at this new increment
  cell_cell_signalling(params);
}

void PetalPhenotype::mrna_protein_rk_step_stoch(CellsConcentrations &k_mrnas,
                                                CellsConcentrations &k_proteins,
                                                CellsConcentrations &G_mrnas,
                                                CellsConcentrations &G_proteins,
                                                const Parameters &params) {
  std::size_t tfbs_offset = 0;

  // Calculate k_n for genes
  for (std::size_t gene_i = 0; gene_i < k_mrnas.size(); gene_i++) {
    // No mRNA for dimer genes
    if (!Gene::is_dimer(gene_types[gene_i], params)) {
      for (std::size_t n = 0, rn = 0; n < params.n_dev_cells; n++, rn += 2) {
        double enhancer = dmrna_dt_enhancer(gene_i, n, tfbs_offset);
        double decay = dmrna_dt_decay(gene_i, n);

#ifdef USE_ITO_SDE
        const double ito_corr =
            dmrna_dt_stoch_ito_correction(gene_i, n, enhancer, decay);
        k_mrnas[gene_i][n] = enhancer - decay + ito_corr;
#else
        k_mrnas[gene_i][n] = enhancer - decay;
#endif

        double W1 = Ws_mrna[gene_i][rn];
        double W2 = Ws_mrna[gene_i][rn + 1];

        G_mrnas[gene_i][n] =
            dmrna_dt_stoch_G(enhancer, decay, W1, W2, params.noise_modifier);
      }
    }

    const std::size_t gene_n_tfbs = genes_n_tfbs[gene_i];
    tfbs_offset += gene_n_tfbs;
  }

  // Calculate k_n for proteins
  for (const auto gene_id : unique_gene_ids) {
    const auto &gene_copies = gene_type_copy_idxs[gene_id];

    for (std::size_t n = 0, rn = 0; n < params.n_dev_cells; n++, rn += 2) {
      double transl = dprotein_dt_translation(gene_copies, n);
      double decay = dprotein_dt_decay(gene_id, n, params);

#ifdef USE_ITO_SDE
      const double ito_corr =
          dprotein_dt_stoch_ito_correction(gene_id, n, transl, decay, params);
      k_proteins[gene_id][n] = transl - decay + ito_corr;
#else
      k_proteins[gene_id][n] = transl - decay;
#endif

      double W1 = Ws_protein[gene_id][rn];
      double W2 = Ws_protein[gene_id][rn + 1];

      G_proteins[gene_id][n] =
          dprotein_dt_stoch_G(transl, decay, W1, W2, params.noise_modifier);
    }
  }
}
#endif

void PetalPhenotype::set_constitutive_gene_states(std::size_t gene_i,
                                                  const Parameters &params) {
  for (const auto &[n, mult] : constitutive_cells) {
    mrna_states[gene_i][n] = mult * params.constitutive_gene_conc;
  }
}

[[nodiscard]] inline double PetalPhenotype::dmrna_dt_enhancer(
    std::size_t gene_i, std::size_t n, std::size_t tfbs_offset) const {
  return get_gene_transcription(gene_i, n, tfbs_offset);
}

[[nodiscard]] inline double PetalPhenotype::dmrna_dt_decay(std::size_t gene_i,
                                                           std::size_t n) const {
  const double gene_decay = genes_decay_rates[gene_i];
  const double mrna_i = mrna_states_k[gene_i][n];
  return gene_decay * mrna_i;
}

#ifdef USE_STOCHASTIC_DIFF
[[nodiscard]] inline double PetalPhenotype::dmrna_dt_stoch_G(
    double enhancer, double decay, double W1, double W2,
    double noise_modifier) const {
  return noise_modifier *
         (W1 * std::sqrt(std::abs(enhancer)) - W2 * std::sqrt(std::abs(decay)));
}

[[nodiscard]] inline double PetalPhenotype::dmrna_dt_stoch_ito_correction(
    double gene_i, std::size_t n, double enhancer, double decay) const {
  if (decay < 1e-3) {
    return 0.0;
  }

  const double gene_decay_coeff = genes_decay_rates[gene_i];
  return gene_decay_coeff / 4.0 * (1.0 - std::sqrt(std::abs(enhancer / decay)));
}
#endif

[[nodiscard]] double PetalPhenotype::dmrna_dt(std::size_t gene_i, std::size_t n,
                                              std::size_t tfbs_offset) const {
  return dmrna_dt_enhancer(gene_i, n, tfbs_offset) - dmrna_dt_decay(gene_i, n);
}

[[nodiscard]] double PetalPhenotype::get_tfbs_activity(std::size_t tfbs_offset,
                                                       std::size_t n) const {
  // NOTE: protein vs signal states are differentiated by their `tfbs_type`
  // in the `map_genes_and_tfbs` method. Protein states are indexed simply
  // by their gene id as usual, and signal states (i.e. the sum of the
  // concentrations of a protein in neighbouring cells) are indexed by
  // `params.n_gene_types + tfbs.gene_id - params.n_diff_gene_types`. That
  // is, signal state sums are appended to the end of the `protein_states_k`
  // vector. This saves us from having to branch in this hot piece of code.
  const std::size_t tfbs_type = tfbs_types[tfbs_offset];
  const double weight = tfbs_weights[tfbs_offset];
  const double binding_affinity2 = tfbs_binding_affinities2[tfbs_offset];
  const double from_protein_conc = protein_states_k[tfbs_type][n];
  const double from_protein_conc2 = from_protein_conc * from_protein_conc;

  return weight * math::hill(from_protein_conc2, binding_affinity2);
}

[[nodiscard]] double PetalPhenotype::get_gene_transcription(
    std::size_t gene_i, std::size_t n, std::size_t tfbs_offset) const {
  const std::size_t gene_n_tfbs = genes_n_tfbs[gene_i];

  // Get mRNA transcription rates based on protein concentrations in the
  // current timestep.
  //
  // Calculate the gene's transcriptional activity by integrating the
  // concentrations of proteins for which it has TFBS(s)
  double transcr = 0.0;
  // Unroll this loop by steps of two
  constexpr std::size_t unroll_factor = 2;
  std::size_t j = tfbs_offset;
  for (; j < tfbs_offset + gene_n_tfbs - (gene_n_tfbs % unroll_factor);
       j += unroll_factor) {
    transcr += get_tfbs_activity(j, n) + get_tfbs_activity(j + 1, n);
  }

  // Handle residuals
  for (; j < tfbs_offset + gene_n_tfbs; j++) {
    transcr += get_tfbs_activity(j, n);
  }

  if (transcr > 0.0) {
    const double trscr2 = transcr * transcr;
    const double gene_max_expr = genes_max_exprs[gene_i];
    return gene_max_expr * math::hill(trscr2, 1.0);
  } else {
    return 0.0;
  }
}

[[nodiscard]] double PetalPhenotype::dprotein_dt_translation(
    const std::vector<std::size_t> &gene_copies, std::size_t n) const {
  double transl = 0.0;
  for (const auto gene_i : gene_copies) {
    transl += mrna_states_k[gene_i][n];
  }

  return transl;
}

[[nodiscard]] double PetalPhenotype::dprotein_dt_decay(
    std::size_t gene_id, std::size_t n, const Parameters &params) const {
  return params.protein_decay * protein_states_k[gene_id][n];
}

#ifdef USE_STOCHASTIC_DIFF
[[nodiscard]] inline double PetalPhenotype::dprotein_dt_stoch_G(
    double transl, double decay, double W1, double W2, double noise_modifier) const {
  return noise_modifier *
         (W1 * std::sqrt(std::abs(transl)) - W2 * std::sqrt(std::abs(decay)));
}

[[nodiscard]] inline double PetalPhenotype::dprotein_dt_stoch_ito_correction(
    double gene_id, std::size_t n, double transl, double decay,
    const Parameters &params) const {
  if (decay < 1e-3) {
    return 0.0;
  }

  const double decay_coeff = params.protein_decay;

  return decay_coeff / 4.0 * (1.0 - std::sqrt(std::abs(transl / decay)));
}
#endif

[[nodiscard]] double PetalPhenotype::dprotein_dt(
    std::size_t gene_id, const std::vector<std::size_t> &gene_copies, std::size_t n,
    const Parameters &params) const {
  return dprotein_dt_translation(gene_copies, n) -
         dprotein_dt_decay(gene_id, n, params);
}

#ifdef USE_PIGMENT
#ifdef USE_STOCHASTIC_DIFF
/**
 * Update pigment_States using the stochastic Runge-Kutta method.
 * This method caps max rate of pigment production to prevent occurrence of negative
 * pigment values.
 * It distributes increment of S evenly into antho and flavo pigments.
 * @param params Parameters
 * @param mult1 Multiplier for the first increment
 * @param mult2 Multiplier for the second increment
 */
void PetalPhenotype::update_pigment_states_stoch(const Parameters &params,
                                                 const double mult1,
                                                 const double mult2) {
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    auto d_antho = mult1 * (k1_anthos[n] + G1_anthos[n]) +
                   mult2 * (k2_anthos[n] + G2_anthos[n]);
    auto d_flavo = mult1 * (k1_flavos[n] + G1_flavos[n]) +
                   mult2 * (k2_flavos[n] + G2_flavos[n]);
    if (d_antho + antho_pigments[n] < 0.0) {
      d_antho = -antho_pigments[n];
    }
    if (d_flavo + flavo_pigments[n] < 0.0) {
      d_flavo = -flavo_pigments[n];
    }
    auto dS = -(d_antho + d_flavo);
    if (dS + substrate[n] < 0.0) {
      auto dS_new = -substrate[n];
      d_antho = d_antho * (dS_new / dS);
      d_flavo = d_flavo * (dS_new / dS);
        dS = dS_new;
        if (d_antho + antho_pigments[n] < 0.0) {
          d_antho = -antho_pigments[n];
        }
        if (d_flavo + flavo_pigments[n] < 0.0) {
          d_flavo = -flavo_pigments[n];
        }
      }
    antho_pigments[n] += d_antho;
    flavo_pigments[n] += d_flavo;
    substrate[n] += dS;
  }
}
  void PetalPhenotype::prepare_rk_pigment_states_stoch(
      const std::vector<double> &antho_ks, const std::vector<double> &flavo_ks,
      const std::vector<double> &substrate_ks, const std::vector<double> &antho_Gs,
      const std::vector<double> &flavo_Gs, const std::vector<double> &substrate_Gs,

      double mult, const Parameters &params) {
    // update antho_k, flavo_k, substrate_k using the antho_ks, flavo_ks,
    // antho_Gs, flavo_Gs vectors
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      antho_k[n] =
          antho_pigments[n] + mult * (antho_ks[n] * params.dt + antho_Gs[n]);
      flavo_k[n] =
          flavo_pigments[n] + mult * (flavo_ks[n] * params.dt + flavo_Gs[n]);
      substrate_k[n] =
          std::max(0.0, substrate[n] + mult * (substrate_ks[n] * params.dt - substrate_Gs[n]));
          // cap here to prevent negative substrate values, since it is a substep it would not influence the
    }
    // Do no need to recalculate protein diffusion
    // whether or not use abs?
  }

  void PetalPhenotype::pigment_rk_step_stoch(
                                                std::vector<double> & k_anthos, 
                                                std::vector<double> & k_flavos,
                                                std::vector<double> & k_substrate, 
                                                std::vector<double> & antho_Gs,
                                                std::vector<double> & flavo_Gs, 
                                                std::vector<double> & substrate_Gs,
                                                double dt, 
                                                const Parameters &params) {
    // calc ES
    // since only 1 rnd is needed per pigment, no need to use rn
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      // calculate ES concentration within cell
      calc_ES(n, params);
      const auto da_intermediate = da_dt(n, params);
      const auto df_intermediate = df_dt(n, params);
#ifdef USE_ITO_SDE
      // use Ito correction
      //TODO
      // right now, it is not used
      k_anthos[n] = da_intermediate;
      k_flavos[n] = df_intermediate;
      k_substrate[n] = -(da_intermediate + df_intermediate);
#else
      // no correction
      k_anthos[n] = da_intermediate;
      k_flavos[n] = df_intermediate;
      k_substrate[n] = -(da_intermediate + df_intermediate);
#endif
      // calc G pigments
      double Wa = Ws_antho[n];
      double Wf = Ws_flavo[n];

      antho_Gs[n] = da_dt_stoch_G(da_intermediate, Wa, params.noise_modifier);
      flavo_Gs[n] = df_dt_stoch_G(df_intermediate, Wf, params.noise_modifier);
      substrate_Gs[n] = -(antho_Gs[n] + flavo_Gs[n]);
    }
  }

  [[nodiscard]] inline double PetalPhenotype::da_dt_stoch_G(
      double rate, double Wa, double noise_modifier) const {

    return noise_modifier * Wa * std::sqrt(std::abs(rate));
  }

  [[nodiscard]] inline double PetalPhenotype::df_dt_stoch_G(
      double rate, double Wf, double noise_modifier) const {

    return noise_modifier * Wf * std::sqrt(std::abs(rate));
  }
#endif

  // void PetalPhenotype::update_pigment_states(const Parameters &params) {
  //   // Update pigment and substrate values
  //   for (std::size_t n = 0; n < params.n_dev_cells; n++) {
  //     const double antho_dt = params.dt * (0.25 * k1_anthos[n] + 0.75 *
  //     k2_anthos[n]); const double flavo_dt = params.dt * (0.25 * k1_flavos[n] +
  //     0.75
  //     * k2_flavos[n]);

  //     antho_pigments[n] += antho_dt;
  //     flavo_pigments[n] += flavo_dt;
  //     // dS/dt = -(da/dt + dF/dt)
  //     substrate[n] += -(antho_dt + flavo_dt);
  //   }
  // }

  /**
   * @brief This method prepares a intermediate state for current pigment level
   * and substrate level for the Runge-Kutta method.
   *
   * @param antho_ks k_ns of the anthocyanins
   * @param flavo_ks k_ns of the flavonols
   * @param substrate_ks ns of the substrate
   * @param mult Multiplier of the increment
   * @param params Parameters
   */
  void PetalPhenotype::prepare_rk_pigment_states(
      const std::vector<double> &antho_ks, const std::vector<double> &flavo_ks,
      const std::vector<double> &substrate_ks, double mult,
      const Parameters &params) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      antho_k[n] = antho_pigments[n] + mult * antho_ks[n];
      flavo_k[n] = flavo_pigments[n] + mult * flavo_ks[n];
      substrate_k[n] = substrate[n] + mult * substrate_ks[n];
    }
    // Do no need to recalculate protein diffusion
  }

  /**
   * @brief This method calculate derivatives of the anthocyanin and flavonol
   *
   * @param k_anthos k_n of the anthocyanins
   * @param k_flavos k_n of the flavonols
   * @param k_substrate k_n of the substrate
   * @param params Parameters
   */
  void PetalPhenotype::pigment_rk_step(
      std::vector<double> & k_anthos, std::vector<double> & k_flavos,
      std::vector<double> & k_substrate, double dt, const Parameters &params) {
    // Calculate k_n for anthocyanin and flavonol pigments
    double da_intermediate;
    double df_intermediate;
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      // calculate ES concentration within cell
      calc_ES(n, params);
      da_intermediate = da_dt(n, params);
      df_intermediate = df_dt(n, params);

      // auto [da, df, ds] = normalize_dS_dt(da_intermediate, df_intermediate, n, dt,
      // params);
      //  k_anthos[n] = da;
      //  k_flavos[n] = df;
      //  k_substrate[n] = ds;
      k_anthos[n] = da_intermediate;
      k_flavos[n] = df_intermediate;
      k_substrate[n] = -(da_intermediate + df_intermediate);
      // cap_pigment_values(n);
    }
  }

  // [[nodiscard]] double substrate_mm(double S, const Parameters &params) {
  //   return math::hill(S, params.KM_pigment) * params.k_pigment;
  // }

  /**
   * @brief This method calculates the anthocyanin and flavonol concentrations
   * based on the current protein states and substrate concentration.
   * It is checked that it have matched values with python version
   *
   * @param n Cell index
   * @param params Parameters
   */
  void PetalPhenotype::calc_ES(std::size_t n, const Parameters &params) {
    // const auto antho_E = std::max(0.0, protein_states_k[PRIG_GENE_TYPE][n]);
    // const auto flavo_E = std::max(0.0, protein_states_k[DIG_GENE_TYPE][n]);
    // const auto substrate = std::max(0.0,substrate_k[n]);
    bool err_flag = false;
    if (protein_states_k[PRIG_GENE_TYPE][n] < 0.0 ||
        protein_states_k[DIG_GENE_TYPE][n] < 0.0 || substrate_k[n] < 0.0) {
      err_flag = true;
      /*
      LOG_S(WARNING) << "Negative pigment concentration in cell " << n
                     << ": Anthocyanins: " << protein_states_k[PRIG_GENE_TYPE][n]
                     << ", Flavonols: " << protein_states_k[DIG_GENE_TYPE][n]
                     << ", Substrate: " << substrate_k[n];
      */
    }

    const auto antho_E = protein_states_k[PRIG_GENE_TYPE][n];
    const auto flavo_E = protein_states_k[DIG_GENE_TYPE][n];
    const auto substrate = substrate_k[n];

    const double a = antho_E + flavo_E;
    const double b = -(params.Km_pigment + antho_E + flavo_E + substrate);
    const double c = substrate;

    const double discriminant = b * b - 4 * a *c;
    const double sqrt_disc = std::sqrt(discriminant);

    // Numerically stable quadratic solve, see
    // https://math.stackexchange.com/questions/4000135/quadratic-formula-fails-numerically-at-small-a-coefficients/4000145#4000145
    // c might get very small, b < 0.0
    // take the smaller root as biologically meaningful root

    const double x_small = [&] {
      return 2 * c / (-b + sqrt_disc);  // x_small is the smaller root
    }();
    double x = x_small;
    if (c < 1e-12) {
      x = 0.0;
    }
    if (a < 1e-12) {
      // if a is too small, then the anthocyanin and flavonol concentrations
      // are not affected by the substrate concentration
      x = 0.0;
    }
    antho_ES[n] = antho_E * x;
    flavo_ES[n] = flavo_E * x;
  }

  [[nodiscard]] double PetalPhenotype::da_dt(std::size_t n, const Parameters &params)
      const {
    return antho_ES[n] * params.k_cat_antho;
  }

  [[nodiscard]] double PetalPhenotype::df_dt(std::size_t n, const Parameters &params)
      const {
    return flavo_ES[n] * params.k_cat_flavo;
  }

  /**
   * @brief This method normalizes the change in anthocyanin and flavonol
   * concentrations to the maximum substrate concentration.
   * Used alternative method that will cap the change in the specific sub step not
   * overall step
   * @param da Change in anthocyanin concentration
   * @param df Change in flavonol concentration
   * @param n Cell index
   * @param params Parameters
   * @return A pair containing the normalized rate of anthocyanin and flavonol
   *         synthesis, and the new substrate rate of change.
   * This method is depricated and replaced by a lower limit method.
   */
  std::tuple<double, double, double> PetalPhenotype::normalize_dS_dt(
      const double da, const double df, std::size_t n, double dt,
      const Parameters &params) {
    // Calculate the total change in substrate concentration
    double dProduct = (da + df);
    double dS;
    double da_scaled = da;
    double df_scaled = df;
    // If the substrate concentration is negative, we need to scale down the
    // anthocyanin and flavonol concentrations proportionally
    if (dProduct > substrate_k[n] / dt) {
      dProduct = substrate_k[n] / dt;
      da_scaled = da * dProduct / (da + df);
      df_scaled = df * dProduct / (da + df);
      dS = -dProduct;
      /*
      LOG_S(WARNING) << "Intergrater Step Overshoot in cell "
                     << n << " Capping Applied, capped values:"
                     << " Anthocyanin change: " << da
                     << ", Flavonol change: " << df
                     << ", Substrate change: " << dS;
                     */
    }

    else {
      dS = -dProduct;
    }
    if (dS > 0.0) {
      /*
      LOG_S(WARNING) << "Positive change in substrate concentration: " << dS
                    << " for anthocyanin change: " << da
                    << " and flavonol change: " << df
                    << antho_ES[n] << " " << flavo_ES[n]
                     << " in cell " << n;
      */
      dS = 0.0;  // Prevent positive substrate change
    }
    return {da_scaled, df_scaled, dS};
  }

  /*
   * @brief This method cap the value of pigments to lower limit 0
   * and distribute the error from substrate to  anthocyanin and flavonol based on
   * their ES ratio.
   *
   * @param n Cell index
   */
  void PetalPhenotype::cap_pigment_values(const Parameters &params) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      if (substrate[n] < 0.0) {
        const double substrate_intermediate = substrate[n];
        substrate[n] = 0.0;
        const double antho_ratio = antho_ES[n] / (antho_ES[n] + flavo_ES[n]);
        const double flavo_ratio = flavo_ES[n] / (antho_ES[n] + flavo_ES[n]);
        // Scale the anthocyanin and flavonol concentrations proportionally
        antho_pigments[n] += antho_ratio * substrate_intermediate;
        flavo_pigments[n] += flavo_ratio * substrate_intermediate;
      }
    }
  }
  /**
   * @brief Check that the anthocyanin and flavonol concentrations are non-negative.
   * If any of them is negative, log a warning message.
   */
  void PetalPhenotype::check_states_pigment(const Parameters &params) const {
    // Check that the anthocyanin and flavonol concentrations are non-negative
    std::size_t out_of_bound_err_count = 0;
    std::size_t cons_mass_err_count = 0;
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      if (antho_pigments[n] < 0.0 || flavo_pigments[n] < 0.0 || substrate[n] < 0.0) {
        out_of_bound_err_count++;
        /*
        LOG_S(WARNING) << "Negative pigment concentration in cell " << n
                       << ": Anthocyanins: " << antho_pigments[n]
                       << ", Flavonols: " << flavo_pigments[n]
                       << ", Substrate: " << substrate[n]
                       << ", PRIG_Gene:" << protein_states[PRIG_GENE_TYPE][n]
                       << ", DIG_Gene:" << protein_states[DIG_GENE_TYPE][n];
        */
      }
    }
    //   if (std::abs(antho_pigments[n] + flavo_pigments[n] + substrate[n] -
    //                params.init_substrate_conc) > 1e-6) {
    //     cons_mass_err_count++;
    //     /*
    //     LOG_S(WARNING) << "Conservation of mass error in cell " << n
    //                    << ": Anthocyanins: " << antho_pigments[n]
    //                    << ", Flavonols: " << flavo_pigments[n]
    //                    << ", Substrate: " << substrate[n]
    //                    << ", Total: "
    //                    << antho_pigments[n] + flavo_pigments[n] +
    //                           substrate[n];
    //   }
    //     */
    //   }
    // }
    if (out_of_bound_err_count > 0) {
      LOG_S(WARNING) << "Found " << out_of_bound_err_count
                     << " cells with negative pigment concentrations.";
    }
    // if (cons_mass_err_count > 0) {
    //   LOG_S(WARNING) << "Found " << cons_mass_err_count
    //                  << " cells with conservation of mass errors in pigments.";
    // }
  }
#endif

#ifdef USE_DIMERS
  void PetalPhenotype::update_dimer_states(const Parameters &params) {
    // Update pigment and substrate values
    for (const auto &[a, b, ab] : params.dimer_reactions) {
      const auto &[k_on, k_off] = dimer_ks[ab];
      auto &proteins_a = protein_states[a];
      auto &proteins_b = protein_states[b];
      auto &proteins_ab = protein_states[ab];

      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        const double change = heterodimer_change(proteins_a[n], proteins_b[n],
                                                 proteins_ab[n], k_off / k_on);
        proteins_a[n] += change;
        proteins_b[n] += change;
        proteins_ab[n] -= change;
      }
    }
  }

  /**
   * @brief Returns the change in concentration between [a]_eq and [a], i.e. the
   * change in concentration needed to reach the equilibrium value of [a] (and
   * [b]). Likewise, it is the negative of the change of concentration [ab] needs
   * to reach its equilibrium value.
   *
   * @param a Concentration of monomer a
   * @param b Concentration of monomer b
   * @param ab Concentration of dimer ab
   * @param k_eq k_off/k_on
   * @return Change to reach equilibrium
   */
  [[nodiscard]] double PetalPhenotype::heterodimer_change(
      double a, double b, double ab, double k_eq) const {
    const double x0 = a - b;
    const double x02 = x0 * x0;
    double change = -0.5 * (a + b + k_eq -
                            std::sqrt(x02 + k_eq * (2 * (a + b + 2 * ab) + k_eq)));

    if (change < 0.0) {
      double min_conc = std::min(a, b);
      if (min_conc + change < 0.0) {
        change = -min_conc;
      }
    } else {
      if (ab - change < 0.0) {
        change = ab;
      }
    }

    return change;
  }
#endif

  /**
   * @brief Map the TFBS and genes in a linear genome to contiguous memory.
   * For example, given the genome
   *    TFBS(2) TFBS(0) Gene(0) TFBS(0) Gene(2) TFBS(2) Gene(3)
   * This will be converted to the following vectors
   *    gene_types = [0, 2, 3]
   *    tfbs_types = [2, 0, 0, 2]
   *    genes_n_tfbs = [2, 1, 1]
   *
   * @param genotype Linear genome
   */
  void PetalPhenotype::map_genes_and_tfbs(const Genotype &genotype,
                                          const Parameters &params) {
    std::set<std::size_t> unique_gene_ids_set;

    for (std::size_t gene_i = 0; gene_i < genotype.chromosome.size(); gene_i++) {
      const auto &gene = genotype.chromosome[gene_i];

      genes_n_tfbs.push_back(gene.tfbss.size());
      gene_types.push_back(gene.id);
      unique_gene_ids_set.insert(gene.id);
      genes_max_exprs.push_back(gene.max_expr);
      genes_decay_rates.push_back(gene.decay_rate);
      gene_type_copy_idxs[gene.id].push_back(gene_i);

#ifdef USE_DIMERS
      if (Gene::is_dimer(gene.id, params)) {
        dimer_ks[gene.id] = *gene.ks;
      }
#endif

      for (const auto &tfbs : gene.tfbss) {
        std::size_t tfbs_type = [&]() {
          if (is_signalling_gene_type(tfbs.gene_id, params)) {
            // This will make sure transcription uses the summed concentrations
            // from neighbouring cells for signalling genes
            const std::size_t signal_idx = tfbs.gene_id - params.n_diff_gene_types;
            return params.n_gene_types + signal_idx;
          } else {
            return tfbs.gene_id;
          }
        }();

        tfbs_types.push_back(tfbs_type);
        tfbs_weights.push_back(tfbs.weight);
        tfbs_binding_affinities2.push_back(tfbs.binding_affinity2);
      }
    }

    unique_gene_ids = std::vector<std::size_t>(unique_gene_ids_set.cbegin(),
                                               unique_gene_ids_set.cend());
  }

  void PetalPhenotype::get_diffusing_gene_ids(const Genotype &genome,
                                              const Parameters &params) {
    std::set<std::size_t> diffusing_gene_ids_set;

    for (const auto &gene : genome.chromosome) {
      if (gene.id >= 0 && gene.id < params.n_diff_gene_types) {
        diffusing_gene_ids_set.insert(gene.id);
      }
    }

    diffusing_gene_ids = std::vector<std::size_t>(diffusing_gene_ids_set.cbegin(),
                                                  diffusing_gene_ids_set.cend());
  }

  /**
   * @brief Read all morphologies from disk into memory to minimise disk
   * reads.
   *
   * @param params Parameters
   */
  void init_morphologies(const Parameters &params) {
    LOG_S(INFO) << "Loading " << params.n_morphologies << " morphologies from disk";

    for (std::size_t i = 0; i < params.n_morphologies; i++) {
      fs::path morphology_path = fs::path(params.morphology_database) /
                                 ("morphology_" + std::to_string(i) + ".json");
      const std::vector<double> diff_coeffs = {params.diffusion_coeff};

      morphologies[i] = Morphology(morphology_path, i, params, diff_coeffs, 1);
    }
  }

  /**
   * @brief Read a morphologies from disk if not in memory already, otherwise load
   * from memory.
   *
   * @param id Morphology id
   * @param params Parameters
   * @return Morphology of given id
   */
  [[nodiscard]] Morphology get_morphology(std::size_t id, const Parameters &params) {
    if (morphologies.find(id) == morphologies.end()) [[unlikely]] {
      // Morphology id not in cache, load from disk once and save in memory cache
      fs::path morphology_path = fs::path(params.morphology_database) /
                                 ("morphology_" + std::to_string(id) + ".json");

      if (!fs::exists(morphology_path)) {
        LOG_S(ERROR) << "Cannot find morphology file " << morphology_path;
        exit(-1);
      }

      const std::vector<double> diff_coeffs = {params.diffusion_coeff};

      std::scoped_lock lock{morphologies_write_lock};
      morphologies[id] = Morphology(morphology_path, id, params, diff_coeffs, 1);
    }

    return morphologies[id];
  }

  /**
   * @brief Check if a gene type is a signalling gene type.
   *
   * @param gene_type Gene type
   * @param params Parameters
   * @return True if gene_type is within the signalling gene type range, otherwise
   * false
   */
  [[nodiscard]] bool is_signalling_gene_type(std::size_t gene_type,
                                             const Parameters &params) {
    return gene_type < params.n_diff_gene_types + params.n_signal_gene_types &&
           gene_type >= params.n_diff_gene_types;
  }

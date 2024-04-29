#include "evo/phenotypes/petal.hh"

#include <loguru.hpp>
#include <set>
#include <mutex>

#include "evo/math.hh"
#include "evo/optimise.hh"
#include "evo/parameters.hh"
#include "evo/thread_pool.hh"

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

void PetalPhenotype::pre_run(const Parameters &) {}

void PetalPhenotype::pre_run_thread(const Parameters &params) {
  sqrt_dt_vec = std::sqrt(params.dt);
}

PetalPhenotype::PetalPhenotype(const Genotype &genotype,
                               const Parameters &params, rng::RNG &rng)
    : mrna_states(genotype.n_genes,
                  std::vector<double>(params.n_dev_cells, 0.0)),
      protein_states(params.n_gene_types,
                     std::vector<double>(params.n_dev_cells, 0.0)),
      mrna_transcr_activity_k(genotype.n_genes,
                              std::vector<double>(params.n_dev_cells, 0.0)),
      protein_states_k(params.n_gene_types + params.n_signal_gene_types,
                       std::vector<double>(params.n_dev_cells, 0.0)),

      k1_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      k1_proteins(params.n_gene_types,
                  std::vector<double>(params.n_dev_cells, 0.0)),
      k2_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      k2_proteins(params.n_gene_types,
                  std::vector<double>(params.n_dev_cells, 0.0)),
      gene_type_copy_idxs(params.n_gene_types, std::vector<std::size_t>())
#ifdef USE_PIGMENT
      ,
      antho_pigments(params.n_dev_cells, 0.0),
      flavo_pigments(params.n_dev_cells, 0.0),
      substrate(params.n_dev_cells, params.init_substrate_conc),

      substrate_k(params.n_dev_cells, 0.0),

      k1_anthos(params.n_dev_cells, 0.0),
      k1_flavos(params.n_dev_cells, 0.0),
      k2_anthos(params.n_dev_cells, 0.0),
      k2_flavos(params.n_dev_cells, 0.0)
#endif
#ifdef USE_STOCHASTIC_DIFF
      ,
      G1_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      G1_proteins(params.n_gene_types,
                  std::vector<double>(params.n_dev_cells, 0.0)),
      G2_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      G2_proteins(params.n_gene_types,
                  std::vector<double>(params.n_dev_cells, 0.0)),
      Ws_mrna(std::vector<std::vector<double>>(
          genotype.n_genes, std::vector<double>(params.n_dev_cells * 2, 0.0))),
      Ws_protein(std::vector<std::vector<double>>(
          params.n_gene_types,
          std::vector<double>(params.n_dev_cells * 2, 0.0)))
#endif
{
  // Map all genes and TFBSs to lists contiguous in memory
  this->map_genes_and_tfbs(genotype, params);

  // Save the diffusing genes present in genome for diffusion
  this->get_diffusing_gene_ids(genotype, params);

  // Assign random morphology
  std::uniform_int_distribution<std::size_t> morph_dist(
      0, params.n_morphologies - 1);
  std::size_t rand_idx = morph_dist(rng);
  this->set_morphology(rand_idx, params);
}

void PetalPhenotype::determine_fitness(const Parameters &params,
                                       [[maybe_unused]] rng::RNG &rng) {
  this->set_initial_gene_states(params);

  Solver solver;
  this->configure_solver(solver);

  Eigen::MatrixXd b(params.n_dev_cells, this->diffusing_gene_ids.size());

  double running_fitness = 0.0;

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
#ifdef USE_STOCHASTIC_DIFF
    this->intracellular_dynamics_stoch(params, rng);
#else
    this->intracellular_dynamics(params);
#endif

    this->diffusion(params, b, solver);

    // Sample fitness between time points params.n_dev_steps -
    // params.fitness_n_dev_steps, and params.n_dev_steps
    if (i > params.n_dev_steps - params.fitness_n_dev_steps) {
      // If it's the first step in which we calculate fitness, calculate the
      // morphology target
      if (i == params.n_dev_steps - params.fitness_n_dev_steps + 1) {
        this->determine_bullseye_targets(params);
      }

      running_fitness += this->current_fitness(params);
    }
  }

  this->fitness = running_fitness / (double)params.fitness_n_dev_steps;
}

/**
 * @brief This function initialises the mRNA states of special genes such as
 * constitutively expressed (i.e. morphogen/signal) genes and the housekeeping
 * gene (if enabled)
 *
 * @param params Parameters
 */
void PetalPhenotype::set_initial_gene_states(const Parameters &params) {
  // Set constitutively expressed genes and housekeeping gene
  for (std::size_t gene_i = 0; gene_i < this->mrna_states.size(); gene_i++) {
    const std::size_t gene_id = this->gene_types[gene_i];

    // Is the gene the constitutively expressed gene?
    if (gene_id == params.constitutive_gene_type) {
      this->set_constitutive_gene_states(gene_i, params);
    }

    if (params.use_housekeeping_gene) {
      // Is the gene the housekeeping gene?
      if (gene_id == params.housekeeping_gene_type) {
        for (std::size_t n = 0; n < params.n_dev_cells; n++) {
          this->mrna_states[gene_i][n] = params.housekeeping_gene_initial_conc;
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

  phenotype["protein_states"] = this->protein_states;
#ifdef USE_PIGMENT
  phenotype["antho_pigments"] = this->antho_pigments;
  phenotype["flavo_pigments"] = this->flavo_pigments;
  phenotype["substrate"] = this->substrate;
#endif

  return phenotype;
}

void PetalPhenotype::reset(const Genotype &genotype, const Parameters &params) {
  // Initialise state and integration vectors
  const std::size_t n_dev_cells = params.n_dev_cells;
  const std::size_t genotype_n_gene_types = genotype.n_genes;
  const std::size_t n_gene_types = params.n_gene_types;
  const std::size_t n_signal_gene_types = params.n_signal_gene_types;

  this->mrna_states = CellsConcentrations(
      genotype_n_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->protein_states =
      CellsConcentrations(n_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->mrna_transcr_activity_k = CellsConcentrations(
      genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0));

  this->protein_states_k =
      CellsConcentrations(params.n_gene_types + n_signal_gene_types,
                          std::vector<double>(n_dev_cells, 0.0));

  this->k1_mrnas = CellsConcentrations(genotype_n_gene_types,
                                       std::vector<double>(n_dev_cells, 0.0));
  this->k1_proteins = CellsConcentrations(
      params.n_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->k2_mrnas = CellsConcentrations(genotype_n_gene_types,
                                       std::vector<double>(n_dev_cells, 0.0));
  this->k2_proteins = CellsConcentrations(
      params.n_gene_types, std::vector<double>(n_dev_cells, 0.0));

  this->gene_type_copy_idxs = std::vector<std::vector<std::size_t>>(
      params.n_gene_types, std::vector<std::size_t>());

#ifdef USE_PIGMENT
  this->antho_pigments = std::vector<double>(n_dev_cells, 0.0);
  this->flavo_pigments = std::vector<double>(n_dev_cells, 0.0);
  this->substrate =
      std::vector<double>(n_dev_cells, params.init_substrate_conc);

  this->substrate_k = std::vector<double>(n_dev_cells, 0.0);

  this->k1_anthos = std::vector<double>(params.n_dev_cells, 0.0);
  this->k1_flavos = std::vector<double>(params.n_dev_cells, 0.0);
  this->k2_anthos = std::vector<double>(n_dev_cells, 0.0);
  this->k2_flavos = std::vector<double>(n_dev_cells, 0.0);
#endif

#ifdef USE_STOCHASTIC_DIFF
  this->G1_mrnas = CellsConcentrations(genotype_n_gene_types,
                                       std::vector<double>(n_dev_cells, 0.0));
  this->G1_proteins = CellsConcentrations(
      params.n_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->G2_mrnas = CellsConcentrations(genotype_n_gene_types,
                                       std::vector<double>(n_dev_cells, 0.0));
  this->G2_proteins = CellsConcentrations(
      params.n_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->Ws_mrna = std::vector<std::vector<double>>(
      genotype.n_genes, std::vector<double>(params.n_dev_cells * 2, 0.0)),
  this->Ws_protein = std::vector<std::vector<double>>(
      params.n_gene_types, std::vector<double>(params.n_dev_cells * 2, 0.0));
#endif

  // Map all genes and TFBSs to lists contiguous in memory
  this->map_genes_and_tfbs(genotype, params);

  // Save the diffusing genes present in genome for diffusion
  this->get_diffusing_gene_ids(genotype, params);
}

void PetalPhenotype::set_morphology(std::size_t id, const Parameters &params) {
  this->morphology_id = id;
  this->morphology = get_morphology(this->morphology_id, params);

  // Get cells which constitutively express the morphogen
  this->constitutive_cells.clear();

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const bool is_constitutive_cell =
        this->morphology.cells[n].is_constitutive == 1;
    const double multiplier = this->morphology.cells[n].mult;

    if (is_constitutive_cell) {
      this->constitutive_cells.push_back({n, multiplier});
    }
  }
}

void PetalPhenotype::configure_solver(Solver &solver) {
  solver.analyzePattern(this->morphology.diffusion_laplacians[0]);
  solver.factorize(this->morphology.diffusion_laplacians[0]);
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
[[nodiscard]] static double dist_to_target(double x, double t,
                                           double expression_target) {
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
  const double fitness = std::pow(100, score);

  return fitness;
}

[[nodiscard]] double PetalPhenotype::current_fitness(
    const Parameters &params) const {
  const auto &[r_x, r_y] = this->bullseye_proportions;

#ifdef USE_PIGMENT
  return bullseye_fitness(this->morphology, this->antho_states,
                          this->flavo_states, params, r_x, r_y);
#else
  return bullseye_fitness(this->morphology, this->protein_states, params, r_x,
                          r_y);
#endif
}

void PetalPhenotype::determine_bullseye_targets(const Parameters &params) {
  if (params.fitness_fixed_bullseye) {
    // Fixed bullseye target
    const double f_r = 0.94 * params.c_x;
    const double r_x = f_r * 1.18;
    const double r_y = f_r * 1 + params.e_r / 3.575;

    this->bullseye_proportions = {r_x, r_y};
  } else {
    // Flexible bullseye target, optimise r_y to maximise fitness

    // Minimum and maximum bullseye dimensions
    const double max_bullseye_radius = 78.24 - 2 * 5.0;
    const double min_bullseye_radius = params.e_r + 8.0;

#ifdef USE_PIGMENT
    std::function<double(double)> opt_f = [&](double r_y) {
      const double r_x = 1.02 * r_y;
      return -bullseye_fitness(this->morphology, this->antho_states,
                               this->flavo_states, params, r_x, r_y);
    };
#else
    std::function<double(double)> opt_f = [&](double r_y) {
      const double r_x = 1.02 * r_y;
      return -bullseye_fitness(this->morphology, this->protein_states, params,
                               r_x, r_y);
    };
#endif

    const double opt_ry = optimise::minimise_scalar_bounded(
        opt_f, min_bullseye_radius, max_bullseye_radius);

    this->bullseye_proportions = {opt_ry * 1.02, opt_ry};
  }
}

void PetalPhenotype::diffusion(const Parameters &params, Eigen::MatrixXd &b,
                               const Solver &solver) {
  // Fill b matrix
  std::size_t d_idx = 0;
  for (const auto d : this->diffusing_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      b(n, d_idx) = this->protein_states[d][n];
    }

    d_idx++;
  }

  Eigen::MatrixXd x = solver.solve(b);

  // Copy result (x matrix) to protein states
  d_idx = 0;
  for (const auto d : this->diffusing_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->protein_states[d][n] = x(n, d_idx);
    }

    d_idx++;
  }
}

void PetalPhenotype::cell_cell_signalling(const Parameters &params) {
  const auto &interaction_lists = this->morphology.interaction_list;
  const auto &cells = this->morphology.cells;

  for (std::size_t d = 0; d < params.n_signal_gene_types; d++) {
    const std::size_t signal_corrected_id = params.n_diff_gene_types + d;
    const std::size_t output_idx = params.n_gene_types + d;
    auto &protein_states_k_out = this->protein_states_k[output_idx];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      protein_states_k_out[n] = 0.0;

      for (const auto &nb : interaction_lists[n]) {
        protein_states_k_out[n] +=
            nb.interaction_strength *
            this->protein_states_k[signal_corrected_id][nb.cell_id];
      }

      protein_states_k_out[n] /= cells[n].area;
    }
  }
}

void PetalPhenotype::prepare_genes_transcription_activity(const Parameters &params) {
  for (std::size_t gene_id = 0; gene_id < params.n_gene_types + params.n_signal_gene_types; gene_id++) {
    const auto &tfbs_assoc_genes = this->protein_tfbs_assoc_genes[gene_id];
    const auto &tfbs_idxs_assoc_genes =
        this->protein_tfbs_idxs_assoc_genes[gene_id];
    const auto &gene_protein_states = this->protein_states_k[gene_id];

    for (std::size_t j = 0; j < tfbs_assoc_genes.size(); j++) {
      const std::size_t gene_i = tfbs_assoc_genes[j];
      const std::size_t tfbs_i = tfbs_idxs_assoc_genes[j];

      const double weight = this->tfbs_weights[tfbs_i];
      const double binding_affinity2 = this->tfbs_binding_affinities2[tfbs_i];

      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        const double protein_conc2 =
            gene_protein_states[n] * gene_protein_states[n];

        mrna_transcr_activity_k[gene_i][n] +=
            weight * math::hill(protein_conc2, binding_affinity2);
      }
    }
  }
}

constexpr static double TWO_THIRDS = 2.0 / 3.0;

// ----------------------------------------------
// Deterministic intracellular dynamic functions
// ----------------------------------------------

void PetalPhenotype::intracellular_dynamics(const Parameters &params) {
  // Integrate the system of mRNA, protein, and pigment equations

  // Prepare state variables for k1. For k1, the state variables are just the
  // values at this time step.
  this->mrna_states_k = this->mrna_states;
  std::copy(this->protein_states.cbegin(), this->protein_states.cend(),
            this->protein_states_k.begin());
  this->cell_cell_signalling(params);
  this->prepare_genes_transcription_activity(params);
#ifdef USE_PIGMENT
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    this->substrate_k[n] = substrate_mm(this->substrate[n], params);
  }
#endif

  // Calculate k1 values, i.e. just the derivatives at this point
  this->mrna_protein_rk_step(this->k1_mrnas, this->k1_proteins, params);
#ifdef USE_PIGMENT
  this->pigment_rk_step(this->k1_anthos, this->k1_flavos, params);
#endif

  // Prepare state variables for sampling derivatives at point x + 2/3*dt*k1
  this->prepare_rk_mrna_protein_states(this->k1_mrnas, this->k1_proteins,
                                       TWO_THIRDS * params.dt, params);
#ifdef USE_PIGMENT
  this->prepare_rk_pigment_states(this->k1_anthos, this->k1_flavos,
                                  TWO_THIRDS * params.dt, params);
#endif

  // Calculate k2 values
  this->mrna_protein_rk_step(this->k2_mrnas, this->k2_proteins, params);
#ifdef USE_PIGMENT
  this->pigment_rk_step(this->k2_anthos, this->k2_flavos, params);
#endif

  // Next, update the state variables. We use Ralston's second-order method,
  // which has a minimum local error bound
  // (https://www.ams.org/journals/mcom/1962-16-080/S0025-5718-1962-0150954-0/).
  // Its Butcher tableau is as follows:
  //   0  |  0    0
  //  2/3 | 2/3   0
  //  ---------------
  //      | 1/4  3/4
  //
  // That is, y_{n+1} = y_n + (Δt)(1/4 * k1 + 3/4 * k2)

  // Update mRNA values
  for (std::size_t gene_i = 0; gene_i < this->mrna_states.size(); gene_i++) {
    const std::size_t gene_id = this->gene_types[gene_i];

    // No mRNA for dimer genes
    if (!Gene::is_dimer(gene_id, params)) {
      const auto &k1 = this->k1_mrnas[gene_i];
      const auto &k2 = this->k2_mrnas[gene_i];

      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        this->mrna_states[gene_i][n] +=
            params.dt * (0.25 * k1[n] + 0.75 * k2[n]);
      }
    }

    // Overwrite constitutively expressed gene mRNA variables
    if (gene_id == params.constitutive_gene_type) {
      this->set_constitutive_gene_states(gene_i, params);
    }
  }

  // Update protein values
  for (const auto gene_id : this->unique_gene_ids) {
    const auto &k1 = this->k1_proteins[gene_id];
    const auto &k2 = this->k2_proteins[gene_id];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->protein_states[gene_id][n] +=
          params.dt * (0.25 * k1[n] + 0.75 * k2[n]);
    }
  }

#ifdef USE_PIGMENT
  this->update_pigment_states(params);
#endif

#ifdef USE_DIMERS
  this->update_dimer_states(params);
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
    if (!Gene::is_dimer(this->gene_types[gene_i], params)) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        this->mrna_states_k[gene_i][n] =
            this->mrna_states[gene_i][n] + mult * mrna_ks[gene_i][n];
      }
    }
  }

  for (const auto gene_id : this->unique_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->protein_states_k[gene_id][n] =
          this->protein_states[gene_id][n] + mult * protein_ks[gene_id][n];
    }
  }

  // We also need to recalculate signal states at this new increment
  this->cell_cell_signalling(params);

  this->prepare_genes_transcription_activity(params);
}

void PetalPhenotype::mrna_protein_rk_step(CellsConcentrations &k_mrnas,
                                          CellsConcentrations &k_proteins,
                                          const Parameters &params) {
  std::size_t tfbs_offset = 0;

  // Calculate k_n for genes
  for (std::size_t gene_i = 0; gene_i < k_mrnas.size(); gene_i++) {
    // No mRNA for dimer genes
    if (!Gene::is_dimer(this->gene_types[gene_i], params)) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        k_mrnas[gene_i][n] = this->dmrna_dt(gene_i, n, tfbs_offset);
      }
    }

    const std::size_t gene_n_tfbs = this->genes_n_tfbs[gene_i];
    tfbs_offset += gene_n_tfbs;
  }

  // Calculate k_n for proteins
  for (const auto gene_id : this->unique_gene_ids) {
    const auto &gene_copies = this->gene_type_copy_idxs[gene_id];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      k_proteins[gene_id][n] =
          this->dprotein_dt(gene_id, gene_copies, n, params);
    }
  }
}

// ----------------------------------------------
// Stochastic intracellular dynamic functions
// ----------------------------------------------
//

#ifdef USE_STOCHASTIC_DIFF
void PetalPhenotype::intracellular_dynamics_stoch(const Parameters &params,
                                                  rng::RNG &rng) {
  // Integrate the system of mRNA, protein, and pigment stochastic equations

  // Prepare state variables for k1. For k1, the state variables are just the
  // values at this time step.
  this->mrna_states_k = this->mrna_states;
  std::copy(this->protein_states.cbegin(), this->protein_states.cend(),
            this->protein_states_k.begin());
  this->cell_cell_signalling(params);
#ifdef USE_PIGMENT
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    this->substrate_k[n] = substrate_mm(this->substrate[n], params);
  }
#endif

  this->generate_intracellular_random_numbers(params, rng);

  // Calculate k1 values, i.e. just the derivatives at this point
  this->mrna_protein_rk_step_stoch(this->k1_mrnas, this->k1_proteins,
                                   this->G1_mrnas, this->G1_proteins, params);
#ifdef USE_PIGMENT
  this->pigment_rk_step(this->k1_anthos, this->k1_flavos, params);
#endif

  // Prepare state variables for sampling derivatives at point x + 2/3*dt*k1
  this->prepare_rk_mrna_protein_states_stoch(this->k1_mrnas, this->k1_proteins,
                                             this->G1_mrnas, this->G1_proteins,
                                             TWO_THIRDS, params);
#ifdef USE_PIGMENT
  this->prepare_rk_pigment_states(this->k1_anthos, this->k1_flavos,
                                  TWO_THIRDS * params.dt, params);
#endif

  // Calculate k2 values
  this->mrna_protein_rk_step_stoch(this->k2_mrnas, this->k2_proteins,
                                   this->G2_mrnas, this->G2_proteins, params);
#ifdef USE_PIGMENT
  this->pigment_rk_step(this->k2_anthos, this->k2_flavos, params);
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
  for (std::size_t gene_i = 0; gene_i < this->mrna_states.size(); gene_i++) {
    const std::size_t gene_id = this->gene_types[gene_i];

    // No mRNA for dimer genes
    if (!Gene::is_dimer(gene_id, params)) {
      const auto &k1 = this->k1_mrnas[gene_i];
      const auto &k2 = this->k2_mrnas[gene_i];
      const auto &G1 = this->G1_mrnas[gene_i];
      const auto &G2 = this->G2_mrnas[gene_i];

      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        this->mrna_states[gene_i][n] =
            std::abs(this->mrna_states[gene_i][n] +
                     params.dt * (0.25 * k1[n] + 0.75 * k2[n]) +
                     (0.25 * G1[n] + 0.75 * G2[n]));
      }
    }

    // Overwrite constitutively expressed gene mRNA variables
    if (gene_id == params.constitutive_gene_type) {
      this->set_constitutive_gene_states(gene_i, params);
    }
  }

  // Update protein values
  for (const auto gene_id : this->unique_gene_ids) {
    const auto &k1 = this->k1_proteins[gene_id];
    const auto &k2 = this->k2_proteins[gene_id];
    const auto &G1 = this->G1_proteins[gene_id];
    const auto &G2 = this->G2_proteins[gene_id];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->protein_states[gene_id][n] =
          std::abs(this->protein_states[gene_id][n] +
                   params.dt * (0.25 * k1[n] + 0.75 * k2[n]) +
                   (0.25 * G1[n] + 0.75 * G2[n]));
    }
  }

#ifdef USE_PIGMENT
  this->update_pigment_states(params);
#endif

#ifdef USE_DIMERS
  this->update_dimer_states(params);
#endif
}

constexpr static std::size_t N_SIMD_RANDS =
    rng::Xoshiro256PlusPlus::N_SIMD_RANDS;

void PetalPhenotype::generate_intracellular_random_numbers(
    const Parameters &params, rng::RNG &rng) {
  // Create random numbers for all mRNA and protein equations. We need two
  // random numbers per mRNA and protein equation

  // mRNA random numbers
  for (std::size_t gene_i = 0; gene_i < this->mrna_states.size(); gene_i++) {
    for (std::size_t n = 0, rn = 0;
         n < 2 * params.n_dev_cells / (N_SIMD_RANDS * 2);
         n++, rn += N_SIMD_RANDS * 2) {
      auto rands1 = rng.next_doubles_simd();
      auto rands2 = rng.next_doubles_simd();

      // This function overwrites the (uniformly distributed) rand variables
      // with the normally distributed random variables
      generate_wiener_random(rands1, rands2, sqrt_dt_vec);

      for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
        this->Ws_mrna[gene_i][rn + i] = rands1[i];
      }

      for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
        this->Ws_mrna[gene_i][rn + N_SIMD_RANDS + i] = rands2[i];
      }
    }
  }

  // Protein random numbers
  for (const auto gene_id : this->unique_gene_ids) {
    for (std::size_t n = 0, rn = 0;
         n < 2 * params.n_dev_cells / (N_SIMD_RANDS * 2);
         n++, rn += N_SIMD_RANDS * 2) {
      auto rands1 = rng.next_doubles_simd();
      auto rands2 = rng.next_doubles_simd();

      generate_wiener_random(rands1, rands2, sqrt_dt_vec);

      for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
        this->Ws_protein[gene_id][rn + i] = rands1[i];
      }

      for (std::size_t i = 0; i < N_SIMD_RANDS; i++) {
        this->Ws_protein[gene_id][rn + N_SIMD_RANDS + i] = rands2[i];
      }
    }
  }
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
    if (!Gene::is_dimer(this->gene_types[gene_i], params)) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        this->mrna_states_k[gene_i][n] =
            this->mrna_states[gene_i][n] +
            mult * (mrna_ks[gene_i][n] * params.dt + mrna_Gs[gene_i][n]);
      }
    }
  }

  for (const auto gene_id : this->unique_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->protein_states_k[gene_id][n] =
          this->protein_states[gene_id][n] +
          mult * (protein_ks[gene_id][n] * params.dt + protein_Gs[gene_id][n]);
    }
  }

  // We also need to recalculate signal states at this new increment
  this->cell_cell_signalling(params);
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
    if (!Gene::is_dimer(this->gene_types[gene_i], params)) {
      for (std::size_t n = 0, rn = 0; n < params.n_dev_cells; n++, rn += 2) {
        double enhancer = this->dmrna_dt_enhancer(gene_i, n, tfbs_offset);
        double decay = this->dmrna_dt_decay(gene_i, n);

        k_mrnas[gene_i][n] = enhancer - decay;

        double W1 = this->Ws_mrna[gene_i][rn];
        double W2 = this->Ws_mrna[gene_i][rn + 1];

        G_mrnas[gene_i][n] = this->dmrna_dt_stoch_G(enhancer, decay, W1, W2);
      }
    }

    const std::size_t gene_n_tfbs = this->genes_n_tfbs[gene_i];
    tfbs_offset += gene_n_tfbs;
  }

  // Calculate k_n for proteins
  for (const auto gene_id : this->unique_gene_ids) {
    const auto &gene_copies = this->gene_type_copy_idxs[gene_id];

    for (std::size_t n = 0, rn = 0; n < params.n_dev_cells; n++, rn += 2) {
      double transl = this->dprotein_dt_translation(gene_copies, n);
      double decay = this->dprotein_dt_decay(gene_id, n, params);

      k_proteins[gene_id][n] = transl - decay;

      double W1 = this->Ws_protein[gene_id][rn];
      double W2 = this->Ws_protein[gene_id][rn + 1];

      G_proteins[gene_id][n] = this->dprotein_dt_stoch_G(transl, decay, W1, W2);
    }
  }
}
#endif

void PetalPhenotype::set_constitutive_gene_states(std::size_t gene_i,
                                                  const Parameters &params) {
  for (const auto &[n, mult] : this->constitutive_cells) {
    this->mrna_states[gene_i][n] = mult * params.constitutive_gene_conc;
  }
}

[[nodiscard]] inline double PetalPhenotype::dmrna_dt_enhancer(
    std::size_t gene_i, std::size_t n, std::size_t tfbs_offset) const {
  return this->get_gene_transcription(gene_i, n, tfbs_offset);
}

[[nodiscard]] inline double PetalPhenotype::dmrna_dt_decay(
    std::size_t gene_i, std::size_t n) const {
  const double gene_decay = this->genes_decay_rates[gene_i];
  const double mrna_i = this->mrna_states_k[gene_i][n];
  return gene_decay * mrna_i;
}

#ifdef USE_STOCHASTIC_DIFF
[[nodiscard]] inline double PetalPhenotype::dmrna_dt_stoch_G(double enhancer,
                                                             double decay,
                                                             double W1,
                                                             double W2) const {
  return W1 * std::sqrt(std::abs(enhancer)) - W2 * std::sqrt(std::abs(decay));
}
#endif

[[nodiscard]] double PetalPhenotype::dmrna_dt(std::size_t gene_i, std::size_t n,
                                              std::size_t tfbs_offset) const {
  const double transcr = this->mrna_transcr_activity_k[gene_i][n];
  const double gene_activation = [&]() {
    if (transcr > 0.0) {
      const double trscr2 = transcr * transcr;
      const double gene_max_expr = this->genes_max_exprs[gene_i];
      return gene_max_expr * math::hill(trscr2, 1.0);
    } else {
      return 0.0;
    }
  }();

  return gene_activation - this->dmrna_dt_decay(gene_i, n);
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
  const std::size_t tfbs_type = this->tfbs_types[tfbs_offset];
  const double weight = this->tfbs_weights[tfbs_offset];
  const double binding_affinity2 = this->tfbs_binding_affinities2[tfbs_offset];
  const double from_protein_conc = this->protein_states_k[tfbs_type][n];
  const double from_protein_conc2 = from_protein_conc * from_protein_conc;

  return weight * math::hill(from_protein_conc2, binding_affinity2);
}

[[nodiscard]] double PetalPhenotype::get_gene_transcription(
    std::size_t gene_i, std::size_t n, std::size_t tfbs_offset) const {
  const std::size_t gene_n_tfbs = this->genes_n_tfbs[gene_i];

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
    transcr +=
        this->get_tfbs_activity(j, n) + this->get_tfbs_activity(j + 1, n);
  }

  // Handle residuals
  for (; j < tfbs_offset + gene_n_tfbs; j++) {
    transcr += this->get_tfbs_activity(j, n);
  }

  if (transcr > 0.0) {
    const double trscr2 = transcr * transcr;
    const double gene_max_expr = this->genes_max_exprs[gene_i];
    return gene_max_expr * math::hill(trscr2, 1.0);
  } else {
    return 0.0;
  }
}

[[nodiscard]] double PetalPhenotype::dprotein_dt_translation(
    const std::vector<std::size_t> &gene_copies, std::size_t n) const {
  double transl = 0.0;
  for (const auto gene_i : gene_copies) {
    transl += this->mrna_states_k[gene_i][n];
  }

  return transl;
}

[[nodiscard]] double PetalPhenotype::dprotein_dt_decay(
    std::size_t gene_id, std::size_t n, const Parameters &params) const {
  return params.protein_decay * this->protein_states_k[gene_id][n];
}

#ifdef USE_STOCHASTIC_DIFF
[[nodiscard]] inline double PetalPhenotype::dprotein_dt_stoch_G(
    double transl, double decay, double W1, double W2) const {
  return W1 * std::sqrt(std::abs(transl)) - W2 * std::sqrt(std::abs(decay));
}
#endif

[[nodiscard]] double PetalPhenotype::dprotein_dt(
    std::size_t gene_id, const std::vector<std::size_t> &gene_copies,
    std::size_t n, const Parameters &params) const {
  return this->dprotein_dt_translation(gene_copies, n) -
         this->dprotein_dt_decay(gene_id, n, params);
}

#ifdef USE_PIGMENT
void PetalPhenotype::update_pigment_states(const Parameters &params) {
  // Update pigment and substrate values
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const double antho_dt =
        params.dt * (0.25 * this->k1_anthos[n] + 0.75 * this->k2_anthos[n]);
    const double flavo_dt =
        params.dt * (0.25 * this->k1_flavos[n] + 0.75 * this->k2_flavos[n]);

    this->antho_pigments[n] += antho_dt;
    this->flavo_pigments[n] += flavo_dt;
    // dS/dt = -(da/dt + dF/dt)
    this->substrate[n] += -(antho_dt + flavo_dt);
  }
}

/**
 * @brief This method prepares a copy of the current state's pigment variables
 * sampled at various increments to approximate the next values using a
 * Runge-Kutta method.
 *
 * @param antho_ks k_ns of the anthocyanins
 * @param flavo_ks k_ns of the flavonols
 * @param mult Multiplier of the increment
 * @param params Parameters
 */
void PetalPhenotype::prepare_rk_pigment_states(
    const std::vector<double> &antho_ks, std::vector<double> &flavo_ks,
    double mult, const Parameters &params) {
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    // dS/dt = -(da/dt + dF/dt)
    const double inc = mult * -(antho_ks[n] + flavo_ks[n]);

    this->substrate_k[n] = substrate_mm(this->substrate[n] + inc, params);
  }
}

void PetalPhenotype::pigment_rk_step(std::vector<double> &k_anthos,
                                     std::vector<double> &k_flavos,
                                     const Parameters &params) {
  // Calculate k_n for anthocyanin and flavonol pigments
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    k_anthos[n] = this->da_dt(n, params);
    k_flavos[n] = this->df_dt(n, params);
  }
}

[[nodiscard]] double substrate_mm(double S, const Parameters &params) {
  return math::hill(S, params.KM_pigment) * params.k_pigment;
}

[[nodiscard]] double PetalPhenotype::da_dt(std::size_t n,
                                           const Parameters &params) const {
  const double prig = this->protein_states_k[PRIG_GENE_TYPE][n];
  const double prig2 = prig * prig;
  const double prig4 = prig2 * prig2;

  return math::hill(prig4, params.KHp4) * this->substrate_k[n];
}

[[nodiscard]] double PetalPhenotype::df_dt(std::size_t n,
                                           const Parameters &params) const {
  const double dig = this->protein_states_k[DIG_GENE_TYPE][n];
  const double dig2 = dig * dig;
  const double dig4 = dig2 * dig2;

  return math::hill(dig4, params.KHp4) * this->substrate_k[n];
}
#endif

#ifdef USE_DIMERS
void PetalPhenotype::update_dimer_states(const Parameters &params) {
  // Update pigment and substrate values
  for (const auto &[a, b, ab] : params.dimer_reactions) {
    const auto &[k_on, k_off] = this->dimer_ks[ab];
    auto &proteins_a = this->protein_states[a];
    auto &proteins_b = this->protein_states[b];
    auto &proteins_ab = this->protein_states[ab];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      const double change = this->heterodimer_change(
          proteins_a[n], proteins_b[n], proteins_ab[n], k_off / k_on);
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
[[nodiscard]] double PetalPhenotype::heterodimer_change(double a, double b,
                                                        double ab,
                                                        double k_eq) const {
  const double x0 = a - b;
  const double x02 = x0 * x0;
  double change =
      -0.5 *
      (a + b + k_eq - std::sqrt(x02 + k_eq * (2 * (a + b + 2 * ab) + k_eq)));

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
  this->protein_tfbs_assoc_genes =
      std::vector<std::vector<std::size_t>>(params.n_gene_types + params.n_signal_gene_types,
                                            std::vector<std::size_t>());
  this->protein_tfbs_idxs_assoc_genes =
      std::vector<std::vector<std::size_t>>(params.n_gene_types + params.n_signal_gene_types,
                                            std::vector<std::size_t>());

  for (std::size_t gene_i = 0; gene_i < genotype.chromosome.size(); gene_i++) {
    const auto &gene = genotype.chromosome[gene_i];

    this->genes_n_tfbs.push_back(gene.tfbss.size());
    this->gene_types.push_back(gene.id);
    unique_gene_ids_set.insert(gene.id);
    this->genes_max_exprs.push_back(gene.max_expr);
    this->genes_decay_rates.push_back(gene.decay_rate);
    this->gene_type_copy_idxs[gene.id].push_back(gene_i);

#ifdef USE_DIMERS
    if (Gene::is_dimer(gene.id, params)) {
      this->dimer_ks[gene.id] = *gene.ks;
    }
#endif

    for (const auto &tfbs : gene.tfbss) {
      std::size_t tfbs_type;

      if (is_signalling_gene_type(tfbs.gene_id, params)) {
        // This will make sure transcription uses the summed concentrations from
        // neighbouring cells for signalling genes
        const std::size_t signal_idx = tfbs.gene_id - params.n_diff_gene_types;
        tfbs_type = params.n_gene_types + signal_idx;
      } else {
        tfbs_type = tfbs.gene_id;
      }

      this->tfbs_types.push_back(tfbs_type);
      this->tfbs_weights.push_back(tfbs.weight);
      this->tfbs_binding_affinities2.push_back(tfbs.binding_affinity2);

      this->protein_tfbs_assoc_genes[tfbs_type].push_back(gene_i);
      this->protein_tfbs_idxs_assoc_genes[tfbs_type].push_back(this->tfbs_types.size() - 1);
    }
  }

  this->unique_gene_ids = std::vector<std::size_t>(unique_gene_ids_set.cbegin(),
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

  this->diffusing_gene_ids = std::vector<std::size_t>(
      diffusing_gene_ids_set.cbegin(), diffusing_gene_ids_set.cend());
}

/**
 * @brief Read all morphologies from disk into memory to minimise disk
 * reads.
 *
 * @param params Parameters
 */
void init_morphologies(const Parameters &params) {
  LOG_S(INFO) << "Loading " << params.n_morphologies
              << " morphologies from disk";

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
[[nodiscard]] Morphology get_morphology(std::size_t id,
                                        const Parameters &params) {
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

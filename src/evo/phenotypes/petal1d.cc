#include "evo/phenotypes/petal1d.hh"

#include <loguru.hpp>
#include <mutex>
#include <set>

#include "evo/math.hh"
#include "evo/optimise.hh"
#include "evo/parameters.hh"
#include "evo/thread_pool.hh"

constexpr std::size_t PATTERN_GENE_ID = 7;
constexpr std::size_t NECTAR_GENE_ID = 8;

bool is_signalling_gene_type(std::size_t gene_type, const Parameters &params);

void Petal1DPhenotype::pre_run(const Parameters &) {}

void Petal1DPhenotype::pre_run_thread(const Parameters &) {}

Petal1DPhenotype::Petal1DPhenotype(const Genotype &genotype,
                                   const Parameters &params, rng::RNG &)
    : mrna_states(genotype.n_genes,
                  std::vector<double>(params.n_dev_cells, 0.0)),
      protein_states(params.n_gene_types,
                     std::vector<double>(params.n_dev_cells, 0.0)),
      protein_states_k(params.n_gene_types + params.n_signal_gene_types,
                       std::vector<double>(params.n_dev_cells, 0.0)),

      k1_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      k1_proteins(params.n_gene_types,
                  std::vector<double>(params.n_dev_cells, 0.0)),
      k2_mrnas(genotype.n_genes, std::vector<double>(params.n_dev_cells, 0.0)),
      k2_proteins(params.n_gene_types,
                  std::vector<double>(params.n_dev_cells, 0.0)),
      gene_type_copy_idxs(params.n_gene_types, std::vector<std::size_t>()) {
  this->set_morphology(params);

  // Map all genes and TFBSs to lists contiguous in memory
  this->map_genes_and_tfbs(genotype, params);

  // Save the diffusing genes present in genome for diffusion
  this->get_diffusing_gene_ids(genotype, params);
}

void Petal1DPhenotype::determine_fitness(const Parameters &params,
                                         [[maybe_unused]] rng::RNG &rng) {
  this->set_initial_gene_states(params);

  Solver solver;
  this->configure_solver(solver);

  Eigen::MatrixXd b(params.n_dev_cells, this->diffusing_gene_ids.size());

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
    this->intracellular_dynamics(params);

    this->diffusion(params, b, solver);
  }

  // First, count the number of pigmented (i.e. has expression of 7 of > 100)
  // cells
  std::size_t number_pigmented_cells = 0;

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const double pigment_expression = this->protein_states[PATTERN_GENE_ID][n];

    if (pigment_expression > 100.0) {
      number_pigmented_cells++;
    }
  }

  double frac_pigmented_cells = number_pigmented_cells / (double)params.n_dev_cells;

  // We want the fraction of pigmented cells to be between F_s (1/3) and F_e (1/2)
  const double F_s = 1.0 / 3.0;
  const double F_e = 1.0 / 2.0;

  if (frac_pigmented_cells >= F_s && frac_pigmented_cells <= F_e) {
    this->fitness = 1.0;
  } else if (frac_pigmented_cells < F_s) {
    this->fitness = frac_pigmented_cells / F_s;
  } else if (frac_pigmented_cells > F_e) {
    this->fitness = 1 + (F_e - frac_pigmented_cells) / F_s;
  }

  // Fitness can't be zero for roulette wheel selection
  this->fitness = std::pow(100, this->fitness);

  // Set nectar
  this->calculate_nectar(params);
}

void Petal1DPhenotype::calculate_nectar(const Parameters &params) {
  this->nectar = 0.0;

  // Nectar is the sum of gene 8
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    this->nectar += this->protein_states[NECTAR_GENE_ID][n];
  }
}

void Petal1DPhenotype::set_morphology(const Parameters &params) {
  const std::vector<double> diff_coeffs = {params.diffusion_coeff};
  this->morphology = Morphology(params, diff_coeffs, 1);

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

/**
 * @brief This function initialises the mRNA states of special genes such as
 * constitutively expressed (i.e. morphogen/signal) genes and the housekeeping
 * gene (if enabled)
 *
 * @param params Parameters
 */
void Petal1DPhenotype::set_initial_gene_states(const Parameters &params) {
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
[[nodiscard]] json Petal1DPhenotype::json_verbose() const {
  json phenotype = *this;

  phenotype["protein_states"] = this->protein_states;

  return phenotype;
}

/**
 * @brief Return a JSON object containing the nectar and pattern of this phenotype
 *
 * @return JSON
 */
[[nodiscard]] json Petal1DPhenotype::get_nectar_and_pattern() const {
  json nectar_pattern;

  nectar_pattern["nectar"] = this->nectar;
  nectar_pattern["pattern"] = this->protein_states[PATTERN_GENE_ID];

  return nectar_pattern;
}

void Petal1DPhenotype::reset(const Genotype &genotype,
                             const Parameters &params) {
  // Initialise state and integration vectors
  const std::size_t n_dev_cells = params.n_dev_cells;
  const std::size_t genotype_n_gene_types = genotype.n_genes;
  const std::size_t n_gene_types = params.n_gene_types;
  const std::size_t n_signal_gene_types = params.n_signal_gene_types;

  this->mrna_states = CellsConcentrations(
      genotype_n_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->protein_states =
      CellsConcentrations(n_gene_types, std::vector<double>(n_dev_cells, 0.0));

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

  // Map all genes and TFBSs to lists contiguous in memory
  this->map_genes_and_tfbs(genotype, params);

  // Save the diffusing genes present in genome for diffusion
  this->get_diffusing_gene_ids(genotype, params);
}

void Petal1DPhenotype::configure_solver(Solver &solver) {
  solver.analyzePattern(this->morphology.diffusion_laplacians[0]);
  solver.factorize(this->morphology.diffusion_laplacians[0]);
}

void Petal1DPhenotype::diffusion(const Parameters &params, Eigen::MatrixXd &b,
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

void Petal1DPhenotype::cell_cell_signalling(const Parameters &params) {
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

constexpr static double TWO_THIRDS = 2.0 / 3.0;

// ----------------------------------------------
// Deterministic intracellular dynamic functions
// ----------------------------------------------

void Petal1DPhenotype::intracellular_dynamics(const Parameters &params) {
  // Integrate the system of mRNA, protein, and pigment equations

  // Prepare state variables for k1. For k1, the state variables are just the
  // values at this time step.
  this->mrna_states_k = this->mrna_states;
  std::copy(this->protein_states.cbegin(), this->protein_states.cend(),
            this->protein_states_k.begin());
  this->cell_cell_signalling(params);

  // Calculate k1 values, i.e. just the derivatives at this point
  this->mrna_protein_rk_step(this->k1_mrnas, this->k1_proteins, params);

  // Prepare state variables for sampling derivatives at point x + 2/3*dt*k1
  this->prepare_rk_mrna_protein_states(this->k1_mrnas, this->k1_proteins,
                                       TWO_THIRDS * params.dt, params);

  // Calculate k2 values
  this->mrna_protein_rk_step(this->k2_mrnas, this->k2_proteins, params);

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
void Petal1DPhenotype::prepare_rk_mrna_protein_states(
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
}

void Petal1DPhenotype::mrna_protein_rk_step(CellsConcentrations &k_mrnas,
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

void Petal1DPhenotype::set_constitutive_gene_states(std::size_t gene_i,
                                                    const Parameters &params) {
  for (const auto &[n, mult] : this->constitutive_cells) {
    this->mrna_states[gene_i][n] = mult * params.constitutive_gene_conc;
  }
}

[[nodiscard]] inline double Petal1DPhenotype::dmrna_dt_enhancer(
    std::size_t gene_i, std::size_t n, std::size_t tfbs_offset) const {
  return this->get_gene_transcription(gene_i, n, tfbs_offset);
}

[[nodiscard]] inline double Petal1DPhenotype::dmrna_dt_decay(
    std::size_t gene_i, std::size_t n) const {
  const double gene_decay = this->genes_decay_rates[gene_i];
  const double mrna_i = this->mrna_states_k[gene_i][n];
  return gene_decay * mrna_i;
}

[[nodiscard]] double Petal1DPhenotype::dmrna_dt(std::size_t gene_i,
                                                std::size_t n,
                                                std::size_t tfbs_offset) const {
  return this->dmrna_dt_enhancer(gene_i, n, tfbs_offset) -
         this->dmrna_dt_decay(gene_i, n);
}

[[nodiscard]] double Petal1DPhenotype::get_tfbs_activity(
    std::size_t tfbs_offset, std::size_t n) const {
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

[[nodiscard]] double Petal1DPhenotype::get_gene_transcription(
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

[[nodiscard]] double Petal1DPhenotype::dprotein_dt_translation(
    const std::vector<std::size_t> &gene_copies, std::size_t n) const {
  double transl = 0.0;
  for (const auto gene_i : gene_copies) {
    transl += this->mrna_states_k[gene_i][n];
  }

  return transl;
}

[[nodiscard]] double Petal1DPhenotype::dprotein_dt_decay(
    std::size_t gene_id, std::size_t n, const Parameters &params) const {
  return params.protein_decay * this->protein_states_k[gene_id][n];
}

[[nodiscard]] double Petal1DPhenotype::dprotein_dt(
    std::size_t gene_id, const std::vector<std::size_t> &gene_copies,
    std::size_t n, const Parameters &params) const {
  return this->dprotein_dt_translation(gene_copies, n) -
         this->dprotein_dt_decay(gene_id, n, params);
}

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
void Petal1DPhenotype::map_genes_and_tfbs(const Genotype &genotype,
                                          const Parameters &params) {
  std::set<std::size_t> unique_gene_ids_set;

  for (std::size_t gene_i = 0; gene_i < genotype.chromosome.size(); gene_i++) {
    const auto &gene = genotype.chromosome[gene_i];

    this->genes_n_tfbs.push_back(gene.tfbss.size());
    this->gene_types.push_back(gene.id);
    unique_gene_ids_set.insert(gene.id);
    this->genes_max_exprs.push_back(gene.max_expr);
    this->genes_decay_rates.push_back(gene.decay_rate);
    this->gene_type_copy_idxs[gene.id].push_back(gene_i);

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
    }
  }

  this->unique_gene_ids = std::vector<std::size_t>(unique_gene_ids_set.cbegin(),
                                                   unique_gene_ids_set.cend());
}

void Petal1DPhenotype::get_diffusing_gene_ids(const Genotype &genome,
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

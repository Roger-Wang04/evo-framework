#include <loguru.hpp>
#include <mutex>

#include "evo/math.hh"
#include "evo/parameters.hh"
#include "evo/phenotypes/petal.hh"

void init_morphologies(const Parameters &params);
Morphology get_morphology(std::size_t id, const Parameters &params);
bool is_signalling_gene_type(std::size_t gene_type, const Parameters &params);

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

void PetalPhenotype::pre_run(const Parameters &) {}

void PetalPhenotype::from_genotype(const Genotype &genotype,
                                   const Parameters &params, rng::RNG &rng) {
  this->reset(genotype, params);

  // Assign random morphology
  std::uniform_int_distribution<std::size_t> morph_dist(
      0, params.n_morphologies - 1);
  std::size_t rand_idx = morph_dist(rng);
  this->set_morphology(rand_idx, params);
}

void PetalPhenotype::determine_fitness(const Parameters &params) {
  Solver solver;
  this->configure_solver(solver);

  Eigen::MatrixXd b(params.n_dev_cells, this->diffusing_gene_ids.size());

  double running_fitness = 0.0;

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
    this->intracellular_dynamics(params);
    this->diffusion(params, b, solver);
    this->cell_cell_signalling(params);

    // calculate the diff and fitness
    if (i > params.n_dev_steps - params.fitness_n_dev_steps) {
      // If it's the first step in which we calculate fitness, calculate the
      // morphology target
      if (i == params.n_dev_steps - params.fitness_n_dev_steps + 1) {
        this->determine_bullseye_targets(params);
      }

      const auto [det_fitness, cell_comp_factor] = this->current_fitness(params);
      running_fitness += det_fitness * cell_comp_factor;
    }
  }

  this->fitness =
      std::max(1.0, running_fitness / (double)params.fitness_n_dev_steps);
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
  phenotype["pigment_states"] = this->pigment_states;
  phenotype["grn"] = this->grn;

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
  this->mrna_states_dt = CellsConcentrations(
      genotype_n_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->protein_states = CellsConcentrations(
      n_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->pigment_states = std::vector<double>(n_dev_cells, 0.0);
  this->signal_states = CellsConcentrations(
      n_signal_gene_types, std::vector<double>(n_dev_cells, 0.0));
  this->transls = CellsConcentrations(
      n_gene_types, std::vector<double>(n_dev_cells, 0.0));

  // Map linear genome to GRN
  this->grn.from_genome(genotype);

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
    const bool is_constitutive_cell = this->morphology.cells[n].type == 1;

    if (is_constitutive_cell) {
      this->constitutive_cells.insert(n);
    }
  }
}

void PetalPhenotype::configure_solver(Solver &solver) {
  solver.analyzePattern(this->morphology.diffusion_laplacians[0]);
  solver.factorize(this->morphology.diffusion_laplacians[0]);
}

[[nodiscard]] std::tuple<double, double> PetalPhenotype::current_fitness(
    const Parameters &params) const {
  double mse = 0.0;
  // Set the target percentage (as a fraction) of purple and cream cells
  const double purple_target = 0.15 * params.n_dev_cells;
  const double cream_target = 0.15 * params.n_dev_cells;
  // Set what concentrations count as purple and cream
  const double target_pigment = 100.0;
  // Set the counters
  std::size_t number_purple_cells = 0;
  std::size_t number_cream_cells = 0;

  // For all cells calculate how far away they are from targets
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const auto pigment = this->pigment_states[n];

    // calculate the squared error
    const double diff_pigment = (pigment - this->bullseye_targets.at(n));
    mse += std::abs(diff_pigment);
    // count purple (but not cream) cells
    if (pigment >= target_pigment) {
      number_purple_cells++;
    }
    // count cream (but not purple) cells
    if (pigment < target_pigment) {
      number_cream_cells++;
    }
  }
  mse /= params.n_dev_cells;
  // Calculate the cell composition penalty
  double purple_penalty = (number_purple_cells < purple_target)
                              ? 1 - ((number_purple_cells - purple_target) *
                                     (number_purple_cells - purple_target) /
                                     ((purple_target) * (purple_target) + 1))
                              : 1;
  double cream_penalty = (number_cream_cells < cream_target)
                             ? 1 - ((number_cream_cells - cream_target) *
                                    (number_cream_cells - cream_target) /
                                    ((cream_target) * (cream_target) + 1))
                             : 1;

  // returns a tuple of the fitness term from Mean Squared Error and the Factor
  // by which the fitness is multiplied to ensure correct cell composition
  return {100.0 / (1 + 0.01 * mse * mse), cream_penalty * purple_penalty};
}

void PetalPhenotype::diffusion(const Parameters &params, Eigen::MatrixXd &b,
                               const Solver &solver) {
  if (this->diffusing_gene_ids.size() == 0) [[unlikely]] {
    // No diffusing gene types, no diffusion to do
    return;
  }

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
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      const std::size_t signal_corrected_id = params.n_diff_gene_types + d;

      this->signal_states[d][n] = 0.0;

      for (const auto &nb : interaction_lists[n]) {
        this->signal_states[d][n] +=
            nb.interaction_strength *
            this->protein_states[signal_corrected_id][nb.cell_id];
      }

      this->signal_states[d][n] /= cells[n].area;
    }
  }
}

void PetalPhenotype::intracellular_dynamics(const Parameters &params) {
  // Before we do anything, update pigment accumulation
  int target_antho_idx =
      params.n_diff_gene_types + params.n_signal_gene_types + 1;

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    this->pigment_states[n] += this->protein_states[target_antho_idx][n] *
                               params.dt * params.k_pigment;
  }

  // Update mRNA states based on transcription rates and decay
  this->update_mrna_states(params);

  // Update protein states
#ifdef USE_DIMERS
    this->update_protein_states_with_dimers(params);
#else
    this->update_protein_states_without_dimers(params);
#endif
}

void PetalPhenotype::update_mrna_states(const Parameters &params) {
  // Reset protein translations
  for (auto &transl : this->transls) {
    std::fill(transl.begin(), transl.end(), 0.0);
  }

  const std::size_t n_genes = this->mrna_states.size();

  // 0 is the morphogen gene
  const std::size_t constitutive_gene_type = 0;

  // First: get protein translation rates based on mRNA concentrations in the
  // current timestep. Calculate the translation rates but don't update protein
  // concentrations yet as we need the current timestep's protein concentrations
  // to calculate the mRNA transcription rates.
  for (std::size_t gene_i = 0; gene_i < n_genes; gene_i++) {
    const std::size_t gene_id = this->gene_types[gene_i];

    // Set constitutively expressed gene mRNA variables
    if (gene_id == constitutive_gene_type) {
      for (const auto n : this->constitutive_cells) {
        this->mrna_states[gene_i][n] = 600.0;
      }
    }

    if (!Gene::is_dimer(gene_id, params)) {
      // Sum all the mRNA concentrations to the correct protein type.
      // That is,
      //   transls[gene_id][n] += mrna_states[gene_i][n]
      // To be used in protein translation integration
      // Note: dimers do not have translation as they can only be formed through
      // dimerisation
      std::transform(this->transls[gene_id].cbegin(),
                     this->transls[gene_id].cend(),
                     this->mrna_states[gene_i].cbegin(),
                     this->transls[gene_id].begin(), std::plus<>{});
    }
  }

  // Second: calculate and update mRNA states (transcription and decay).
  std::size_t tfbs_index = 0;

  for (std::size_t gene_i = 0; gene_i < n_genes; gene_i++) {
    std::vector<double> transcrs(params.n_dev_cells, 0.0);

    const std::size_t gene_id = this->gene_types[gene_i];
    const std::size_t gene_n_tfbs = this->genes_n_tfbs[gene_i];

    if (Gene::is_dimer(gene_id, params)) {
      // Dimers don't do transcription, so we don't need to update its mRNA
      // states
      tfbs_index += gene_n_tfbs;
      continue;
    }

    const double gene_max_expr = this->genes_max_exprs[gene_i];
    const double gene_decay = this->genes_decay_rates[gene_i];

    // Get mRNA transcription rates based on protein concentrations in the
    // current timestep.
    //
    // Calculate the gene's transcriptional activity by integrating the
    // concentrations of proteins for which it has TFBS(s)
    for (std::size_t j = 0; j < gene_n_tfbs; j++) {
      const std::size_t tfbs_type = this->tfbs_types[tfbs_index];
      const double weight = this->tfbs_weights[tfbs_index];
      const double binding_affinity2 =
          this->tfbs_binding_affinities2[tfbs_index];
      const auto &from_protein_concs =
        is_signalling_gene_type(tfbs_type, params)
          ? this->signal_states[tfbs_type - params.n_diff_gene_types]
          : this->protein_states[tfbs_type];

      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        const double from_protein_conc2 =
            from_protein_concs[n] * from_protein_concs[n];
        transcrs[n] +=
            weight * math::hill2(from_protein_conc2, binding_affinity2);
      }

      tfbs_index++;
    }

    // Then calculate and store the change in mRNA concentrations
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      auto &mrna_dt_i = this->mrna_states_dt[gene_i][n];
      const auto &mrna_i = this->mrna_states[gene_i][n];

      const double enhancer = [&]() {
        if (transcrs[n] > 0.0) {
          double trscr2 = transcrs[n] * transcrs[n];
          return gene_max_expr * math::hill2(trscr2, 1.0);
        } else {
          return 0.0;
        }
      }();

      mrna_dt_i = math::rk4_birth_death(mrna_i, enhancer, gene_decay, params.dt,
                                        params.dt_over_24);
    }

    if (this->gene_types[gene_i] == constitutive_gene_type) {
      // Constitutive genes don't change mRNA concentration
      for (const auto n : this->constitutive_cells) {
        this->mrna_states_dt[gene_i][n] = 0.0;
      }
    }
  }

  // Third: update mRNA states
  // Iter over all gene types
  for (std::size_t gene_i = 0; gene_i < n_genes; gene_i++) {
    // Add the change in mRNA to the mRNA concentrations:
    //   mrna_states[gene_i][n] += mrna_states_dt[gene_i][n]
    std::transform(this->mrna_states[gene_i].cbegin(),
                   this->mrna_states[gene_i].cend(),
                   this->mrna_states_dt[gene_i].cbegin(),
                   this->mrna_states[gene_i].begin(), std::plus<>{});
  }
}

void PetalPhenotype::update_protein_states_without_dimers(const Parameters &params) {
  // In the absence of dimers, simply calculate protein translation and decay
  // Iter over all unique gene types
  for (const auto p : this->unique_gene_ids) {
    auto &proteins = this->protein_states[p];
    const auto &transls = this->transls[p];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      proteins[n] += math::rk4_birth_death_dd(
          proteins[n], transls[n], params.protein_decay, params.dd_prod);
    }
  }
}

#ifdef USE_DIMERS
void PetalPhenotype::update_protein_states_with_dimers(const Parameters &params) {
  // In the presence of dimers, we need to calculate all fluxes of the monomer
  // and dimer proteins involved in dimer reactions
  const auto dimer_fluxes = this->get_dimer_fluxes(params);

  // Now that we have the monomer and dimer fluxes, we can update the protein
  // states
  for (const auto p : this->unique_gene_ids) {
    auto &proteins = this->protein_states[p];
    const auto &transls = this->transls[p];

    if (Gene::is_dimer(p, params)) {
      // Dimer protein, its change is only determined by the dimerisation flux,
      // i.e. there is no translation and decay
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        proteins[n] += dimer_fluxes.at(p)[n];
      }
    } else if (this->monomer_gene_ids.contains(p)) {
      // Monomer protein, its change is determined by translation and decay as
      // well as dimerisation fluxes
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        proteins[n] += math::rk4_birth_death_dd(
            proteins[n], transls[n], params.protein_decay, params.dd_prod) +
            dimer_fluxes.at(p)[n];
      }
    } else {
      // Regular protein: not a monomer or dimer, just translation and decay
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        proteins[n] += math::rk4_birth_death_dd(
            proteins[n], transls[n], params.protein_decay, params.dd_prod);
      }
    }
  }
}

std::unordered_map<std::size_t, std::vector<double>>
PetalPhenotype::get_dimer_fluxes(const Parameters &params) {
  std::unordered_map<std::size_t, std::vector<double>> dimer_fluxes;

  // Initialize dimer fluxes for all monomer and dimer proteins
  for (const auto monomer_id : this->monomer_gene_ids) {
    dimer_fluxes[monomer_id].resize(params.n_dev_cells, 0.0);
  }
  for (const auto dimer_id : params.dimer_gene_ids) {
    dimer_fluxes[dimer_id].resize(params.n_dev_cells, 0.0);
  }

  // Calculate dimer fluxes for all dimerisation reactions
  for (const auto &[a, b, ab] : params.dimer_reactions) {
    if (!this->monomer_gene_ids.contains(a)
        || !this->monomer_gene_ids.contains(b)) {
      // One or both monomers not in the genome, no dimerisation fluxes to
      // calculate
      continue;
    }

    const auto &[k_on, k_off] = this->dimer_ks[ab];
    const auto &proteins_a = this->protein_states[a];
    const auto &proteins_b = this->protein_states[b];
    const auto &proteins_ab = this->protein_states[ab];

    if (a != b) {
      // Heterodimerisation
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        const double hetero_flux = math::rk4_hetero_dimer(proteins_a[n],
            proteins_b[n], proteins_ab[n], k_on, k_off, params.dt);
        // rk4_hetero_dimer returns d[A]/dt
        dimer_fluxes[a][n] += hetero_flux;
        dimer_fluxes[b][n] += hetero_flux;
        dimer_fluxes[ab][n] -= hetero_flux;
      }
    } else {
      // Homodimerisation
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        const double homo_flux = math::rk4_homo_dimer(proteins_a[n],
            proteins_ab[n], k_on, k_off, params.dt);
        // rk4_homo_dimer returns d[AA]/dt
        dimer_fluxes[a][n] += -2.0 * homo_flux;
        dimer_fluxes[ab][n] += homo_flux;
      }
    }
  }

  return dimer_fluxes;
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
  for (std::size_t gene_i = 0; gene_i < genotype.chromosome.size(); gene_i++) {
    const auto &gene = genotype.chromosome[gene_i];

    this->genes_n_tfbs.push_back(gene.tfbss.size());
    this->gene_types.push_back(gene.id);
    this->unique_gene_ids.insert(gene.id);
    this->genes_max_exprs.push_back(gene.max_expr);
    this->genes_decay_rates.push_back(gene.decay_rate);
#ifdef USE_DIMERS
    if (Gene::is_dimer(gene.id, params)) {
      this->dimer_ks[gene.id] = *gene.ks;
    }

    // Track monomer gene ids
    for (const auto &[a, b, _ab] : params.dimer_reactions) {
      this->monomer_gene_ids.insert(a);
      this->monomer_gene_ids.insert(b);
    }
#endif

    for (const auto &tfbs : gene.tfbss) {
      this->tfbs_types.push_back(tfbs.gene_id);
      this->tfbs_weights.push_back(tfbs.weight);
      this->tfbs_binding_affinities2.push_back(tfbs.binding_affinity2);
    }
  }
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
      diffusing_gene_ids_set.begin(), diffusing_gene_ids_set.end());
}

void PetalPhenotype::determine_bullseye_targets(const Parameters &params) {
  // Sets the centre of the ellipse
  const double h = params.e_x;
  const double k = params.e_y + params.e_r / 3.575;

  // Finds the major and minor axis of the ellipse using top-most, left-most and
  // right-most purple cells
  const auto [r_x, r_y] = this->determine_ellipse(params);

  // For each cell calculate if it's inside the ellipse (purple) or outside
  // (cream) and calculate the target PRIG and DIG concentrations. Save the
  // target morphology.
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const auto &cell = this->morphology.cells[n];
    const double source_dist = (cell.x - h) * (cell.x - h) / (r_x * r_x) +
                               (cell.y - k) * (cell.y - k) / (r_y * r_y);
    const double pigment_intensity =
        (source_dist <= 1)
            ? 1.0
            : 0.0;  // Used to be antho_intensity = 1 ? source_dist <= 1 : 0
    const double max_conc = 200.0;
    this->bullseye_targets[n] = max_conc * pigment_intensity;
  }
}

std::tuple<double, double> PetalPhenotype::determine_ellipse(
    const Parameters &params) const {
  // Threshold above which we count the cell as purple
  double antho_threshold = 100.0;

  // Get the top-most, right-most and left-most purple cells' coordinates
  // The defaults have been set to have a minimal bullseye
  double top_cell_y = 35.0;
  double left_cell_x = 20.0;
  double right_cell_x = 60.0;
  double left_cell_y = 30.72;
  double right_cell_y = 30.72;

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const auto &cell = this->morphology.cells[n];
    const auto p_antho = this->pigment_states[n];

    if (p_antho > antho_threshold) {
      // Check if top-most central purple cell (within central 20% of the petal
      // width, determined by 8 below)
      if ((cell.y > top_cell_y) && std::abs(cell.x - 40) < 8) {
        top_cell_y = cell.y;
      } else if (cell.y < top_cell_y) {  // Make sure the ellipse can be fitted
        if (cell.x < left_cell_x) {      // Check if left-most purple cell
          left_cell_x = cell.x;
          left_cell_y = cell.y;
        } else if (cell.x > right_cell_x) {  // Check if right-most purple cell
          right_cell_x = cell.x;
          right_cell_y = cell.y;
        }
      }
    }
  }

  // get the x (h) and y (k) coordinates of the centre of the ellipse to be
  // fitted
  const double h = params.e_x;
  const double k = params.e_y + params.e_r / 3.575;

  // get the r_y axis radius
  const double r_y = top_cell_y - k;
  const double r_y2 = r_y * r_y;

  // calculate the ellipse fitted through right-most point
  const double delta_right_x_h = right_cell_x - h;
  const double delta_right_y_k = right_cell_y - k;
  const double numerator_rx_right = delta_right_x_h * delta_right_x_h * r_y2;
  const double denominator_rx_right = r_y2 - delta_right_y_k * delta_right_y_k;
  const double r_x_right = std::sqrt(numerator_rx_right / denominator_rx_right);

  // calculate the ellipse fitted through left-most point
  const double numerator_rx_left = (left_cell_x - h) * (left_cell_x - h) * r_y2;
  const double denominator_rx_left = r_y2 - (left_cell_y - k) * (left_cell_y - k);
  const double r_x_left = std::sqrt(numerator_rx_left / denominator_rx_left);

  // calculate the r_x axis radius
  double r_x = (r_x_right + r_x_left) / 2;
  double r_x2 = r_x * r_x;

  // Check if the ellipse passes the edges of the petal
  // Coordinates taken by looking at the plotted petal
  const double x_edge_petal = 6.22;
  const double y_edge_petal = 18.56;
  const double edge_point_dist =
      (x_edge_petal - h) * (x_edge_petal - h) / r_x2 +
      (y_edge_petal - k) * (y_edge_petal - k) / r_y2;

  // if the edge point lies beyond the ellipse, use it to calculate r_x
  if (edge_point_dist > 1) {
    const double numerator_rx = (x_edge_petal - h) * (x_edge_petal - h) * r_y2;
    const double denominator_rx = r_y2 - (y_edge_petal - k) * (y_edge_petal - k);
    r_x = std::sqrt(numerator_rx / denominator_rx);
  }

  return {r_x, r_y};
}

/**
 * @brief Read all morphologies from disk into memory to minimise disk
 * reads.
 *
 * @param params Parametres
 */
void init_morphologies(const Parameters &params) {
  LOG_S(INFO) << "Loading " << params.n_morphologies
              << " morphologies from disk";

  for (std::size_t i = 0; i < params.n_morphologies; i++) {
    fs::path morphology_path =
        fs::path(params.morphology_database)
        / ("morphology_" + std::to_string(i) + ".json");
    const std::vector<double> diff_coeffs = {params.diffusion_coeff};

    morphologies[i] = Morphology(morphology_path, i, params, diff_coeffs, 1);
  }
}

/**
 * @brief Read a morphologies from disk if not in memory already, otherwise load
 * from memory.
 *
 * @param id Morphology id
 * @param params Parametres
 * @return Morphology of given id
 */
[[nodiscard]] Morphology get_morphology(std::size_t id, const Parameters &params) {
  if (morphologies.find(id) == morphologies.end()) [[unlikely]] {
    // Morphology id not in cache, load from disk once and save in memory cache
    fs::path morphology_path =
        fs::path(params.morphology_database)
        / ("morphology_" + std::to_string(id) + ".json");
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

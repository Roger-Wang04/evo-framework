#include "evo/phenotypes/petal/petal.hh"
#include "evo/parameters.hh"
#include "evo/math.hh"

#include <loguru.hpp>

void init_morphologies(const Parameters &params);
bool is_signalling_gene_type(std::size_t gene_type, const Parameters &params);

/**
 * @brief Collection of all morphologies. Note that this variable is only written to in
 * `pre_run` which is not run from a multithreaded context. Only reads are performed
 * from a multithreaded context (e.g. in `from_genotype`), so no race conditions
 * are possible and thus no mutex is necessary.
 */
std::vector<Morphology> morphologies;

void PetalPhenotype::pre_run(const Parameters &params) {
  // Load morphologies from file and populate morphologies vector
  init_morphologies(params);
}

void PetalPhenotype::init(const Parameters &) {
  this->fitness = -1.0;
}

void PetalPhenotype::from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng) {
  // Assign random morphology
  // TODO: should we assign no duplicates such that there is no bias in what
  // morphologies are represented between generations?
  std::uniform_int_distribution<std::size_t> morph_dist(0, params.n_morphologies - 1);
  std::size_t rand_idx = morph_dist(rng);
  this->morphology = morphologies[rand_idx];

  // Get cells which constitutively express the morphogen
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const bool constitutive_cell = this->morphology.cells[n].type == 1;

    if (constitutive_cell) {
      this->constitutive_cells.insert(n);
    }
  }

  // Map linear genome to GRN
  this->grn.from_genome(genotype);

  this->map_genes_and_tfbs(genotype);

  this->get_diffusing_gene_ids(genotype, params);

  // Initialise state and integration vectors
  this->mrna_states = cells_concentrations(
    genotype.n_genes,
    std::vector<double>(params.n_dev_cells, 0.0)
  );
  this->mrna_states_dt = cells_concentrations(
    genotype.n_genes,
    std::vector<double>(params.n_dev_cells, 0.0)
  );
  this->protein_states = cells_concentrations(
    params.n_gene_types,
    std::vector<double>(params.n_dev_cells, 0.0)
  );
  this->signal_states.resize(params.n_signal_gene_types, params.n_dev_cells);
  this->transls = cells_concentrations(
    params.n_gene_types,
    std::vector<double>(params.n_dev_cells, 0.0)
  );
}

void PetalPhenotype::determine_fitness(const Parameters &params) {
  this->develop(params);

  this->fitness = 1.0;
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    this->fitness += this->protein_states[5][n];
  }
}

void PetalPhenotype::develop(const Parameters &params) {
  solver solver;
  solver.analyzePattern(this->morphology.diffusion_laplacians[0]);
  solver.factorize(this->morphology.diffusion_laplacians[0]);

  Eigen::MatrixXd x(params.n_dev_cells, this->diffusing_gene_ids.size());
  Eigen::MatrixXd b(params.n_dev_cells, this->diffusing_gene_ids.size());

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
    this->diffusion(params, b, x, solver);
    this->cell_cell_signalling(params);
    this->intracellular_dynamics(params);
  }
}

void PetalPhenotype::diffusion(
  const Parameters &params,
  Eigen::MatrixXd &b,
  Eigen::MatrixXd &x,
  solver &solver
) {
  // Fill b matrix
  std::size_t d_idx = 0;
  for (const auto &d : this->diffusing_gene_ids) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      b(n, d_idx) = this->protein_states[d][n];
    }

    d_idx++;
  }

  if (b.sum() > 1e-20) {
    x = solver.solve(b);

    // Copy result (x matrix) to protein states
    std::size_t d_idx = 0;
    for (const auto &d : this->diffusing_gene_ids) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        this->protein_states[d][n] = x(n, d_idx);
      }

      d_idx++;
    }
  }
}

void PetalPhenotype::cell_cell_signalling(const Parameters &params) {
  for (std::size_t d = 0; d < params.n_signal_gene_types; d++) {
    const std::size_t signal_corrected_id = d + params.n_diff_gene_types;
    const auto &protein_states = this->protein_states[signal_corrected_id];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->signal_states(d, n) = protein_states[n];
    }
  }

  this->signal_states *= this->morphology.signalling_matrix;
}

void PetalPhenotype::intracellular_dynamics(const Parameters &params) {
  std::size_t n_genes = this->gene_types.size();

  double trscr2;
  double enhancer;

  // Reset protein translations
  for (auto &transl : this->transls) {
    std::fill(transl.begin(), transl.end(), 0.0);
  }

  // 0 is the morphogen gene
  static const std::size_t constitutive_gene_type = 0;

  // First: calculate change in mRNA states (transcription and decay).
  // This does _not_ update the mRNA states yet, it just calculates the
  // change in mRNA concentrations. We need the mRNA concentrations of the
  // current time step for the protein integration, so we update the mRNA
  // concentrations _after_ updating the protein concentrations.
  std::size_t tfbs_index = 0;

  for (std::size_t gene_i = 0; gene_i < n_genes; gene_i++) {
    std::vector<double> transcrs(params.n_dev_cells, 0.0);

    // const std::size_t gene_id = this->gene_types[gene_i];

    const std::size_t gene_n_tfbs = this->genes_n_tfbs[gene_i];
    const double gene_max_expr = this->genes_max_exprs[gene_i];
    const double gene_decay = this->genes_decay_rates[gene_i];

    // TODO: handle dimers

    // Get mRNA transcription rates based on protein concentrations in the
    // current timestep.
    //
    // Calculate the gene's transcriptional activity by integrating the
    // concentrations of proteins for which it has a TFBSs
    for (std::size_t j = 0; j < gene_n_tfbs; j++) {
      // TODO: this currently doesn't prevent genes counting double towards
      // transcription?
      const std::size_t tfbs_type = this->tfbs_types[tfbs_index];
      const double weight = this->tfbs_weights[tfbs_index];
      const double binding_affinity2 = this->tfbs_binding_affinities2[tfbs_index];

      if (is_signalling_gene_type(tfbs_type, params)) {
        for (std::size_t n = 0; n < params.n_dev_cells; n++) {
          double from_protein_conc = this->signal_states(tfbs_type - params.n_diff_gene_types, n);
          double from_protein_conc2 = from_protein_conc * from_protein_conc;
          transcrs[n] += weight * math::hill2(from_protein_conc2, binding_affinity2);
        }
      } else {
        for (std::size_t n = 0; n < params.n_dev_cells; n++) {
          double from_protein_conc = this->protein_states[tfbs_type][n];
          double from_protein_conc2 = from_protein_conc * from_protein_conc;
          transcrs[n] += weight * math::hill2(from_protein_conc2, binding_affinity2);
        }
      }

      tfbs_index++;
    }

    // Then calculate and store the change in mRNA concentrations
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      auto &mrna_dt_i = this->mrna_states_dt[gene_i][n];
      auto &mrna_i = this->mrna_states[gene_i][n];

      enhancer = 0.0;
      if (transcrs[n] > 0.0) {
        trscr2 = transcrs[n] * transcrs[n];
        enhancer = gene_max_expr * math::hill2(trscr2, 1.0);
      }

      mrna_dt_i = math::rk4_birth_death(mrna_i, enhancer, gene_decay, params.dt);
    }

    // Set constitutively expressed gene mRNA variables
    if (this->gene_types[gene_i] == constitutive_gene_type) {
      for (const auto &n : this->constitutive_cells) {
        this->mrna_states[gene_i][n] = 600.0;
        // Keep change in mRNA concentration 0 for constitutive genes
        this->mrna_states_dt[gene_i][n] = 0.0;
      }
    }
  }

  // Second: get protein translation rates based on mRNA concentrations in the
  // current timestep. Calculate the translation rates but don't update protein
  // concentrations yet as we need the current timestep's protein concentrations
  // to calculate the mRNA transcriptions.
  for (std::size_t gene_i = 0; gene_i < n_genes; gene_i++) {
    const std::size_t gene_id = this->gene_types[gene_i];

    // Sum all the mRNA concentrations to the correct protein type.
    // That is,
    //   transls[gene_id][n] += mrna_states[gene_i][n]
    // To be used in protein translation integration
    std::transform(
      this->transls[gene_id].cbegin(),
      this->transls[gene_id].cend(),
      this->mrna_states[gene_i].cbegin(),
      this->transls[gene_id].begin(),
      std::plus<>{}
    );
  }

  // Third: update mRNA states
  // Iter over all gene types
  for (std::size_t m = 0; m < this->mrna_states.size(); m++) {
    // Add the change in mRNA to the mRNA concentrations:
    //   mrna_states[m][n] += mrna_states_dt[m][n]
    std::transform(
      this->mrna_states[m].cbegin(),
      this->mrna_states[m].cend(),
      this->mrna_states_dt[m].cbegin(),
      this->mrna_states[m].begin(),
      std::plus<>{}
    );
  }

  // Fourth and finally: update protein states
  // Iter over all gene types
  for (const auto &p : this->unique_gene_ids) {
  // for (std::size_t p = 0; p < params.n_gene_types; p++) {
    auto &proteins = this->protein_states[p];
    const auto &transls = this->transls[p];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      proteins[n] += math::rk4_birth_death(
        proteins[n],
        transls[n],
        params.protein_decay,
        params.dt
      );
    }
  }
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
void PetalPhenotype::map_genes_and_tfbs(const LinearGenome &genotype) {
  for (std::size_t gene_i = 0; gene_i < genotype.chromosome.size(); gene_i++) {
    const auto &gene = genotype.chromosome[gene_i];

    this->genes_n_tfbs.push_back(gene.tfbss.size());
    this->gene_types.push_back(gene.id);
    this->unique_gene_ids.insert(gene.id);
    this->genes_max_exprs.push_back(gene.max_expr);
    this->genes_decay_rates.push_back(gene.decay_rate);

    for (const auto &tfbs : gene.tfbss) {
      this->tfbs_types.push_back(tfbs.gene_id);
      this->tfbs_weights.push_back(tfbs.weight);
      this->tfbs_binding_affinities2.push_back(tfbs.binding_affinity2);
    }
  }
}

void PetalPhenotype::get_diffusing_gene_ids(const LinearGenome &genome, const Parameters &params) {
  for (const auto &gene : genome.chromosome) {
    if (gene.id >= 0 && gene.id < params.n_diff_gene_types) {
      this->diffusing_gene_ids.insert(gene.id);
    }
  }
}

/**
 * @brief Read all morphologies from disk into memory to prevent unnecessary disk
 * reads.
 *
 * @param params Parametres
 */
void init_morphologies(const Parameters &params) {
  fs::path morphology_dir(params.morphology_database);

  LOG_S(INFO) << "Loading morphologies from disk";

  for (std::size_t i = 0; i < params.n_morphologies; i++) {
    fs::path morphology_path = morphology_dir / ("morphology_" + std::to_string(i) + ".json");
    Morphology morphology(morphology_path, i, params, {params.diffusion_coeff});

    morphologies.push_back(morphology);
  }
}

bool is_signalling_gene_type(std::size_t gene_type, const Parameters &params) {
  std::int8_t mini = params.n_diff_gene_types;
  std::int8_t maxi = mini + params.n_signal_gene_types - 1;

  // Sneaky efficient interval check.
  // Checks if mini <= protein_type <= maxi, i.e. if the gene is a signalling gene.
  return (std::uint8_t)((std::int8_t)gene_type - mini) <= (std::uint8_t)(maxi - mini);
}


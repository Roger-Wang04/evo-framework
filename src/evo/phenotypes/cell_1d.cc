#include "evo/phenotypes/cell_1d.hh"
#include "evo/parameters.hh"
#include "evo/math.hh"

#include <loguru.hpp>

bool is_signalling_gene_type(std::size_t gene_type, const Parameters &params);

void Cell1DPhenotype::pre_run(const Parameters &) {}

void Cell1DPhenotype::init(const Parameters &) {}

void Cell1DPhenotype::from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &) {
  // Map linear genome to GRN
  this->grn.from_genome(genotype);

  // Remove unused vertices to save computation down the road
  this->grn_pruned = this->grn;
  this->grn_pruned.prune_unused_vertices(params);

  this->get_diffusing_gene_ids(genotype, params);

  this->neighbours_map = std::vector<std::vector<std::size_t>>(params.n_dev_cells);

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

void Cell1DPhenotype::determine_fitness(const Parameters &params) {
  this->develop(params);

  this->fitness = 1.0;
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    this->fitness += this->protein_states[5][n];
  }
}

void Cell1DPhenotype::develop(const Parameters &params) {
  this->init_neighbours_map(params);
  this->init_diffusion_laplacian(params);
  this->init_signaling_matrix(params);

  solver solver;
  solver.analyzePattern(this->diffusion_laplacian);
  solver.factorize(this->diffusion_laplacian);

  Eigen::MatrixXd x(params.n_dev_cells, this->diffusing_gene_ids.size());
  Eigen::MatrixXd b(params.n_dev_cells, this->diffusing_gene_ids.size());

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
    this->diffusion(params, b, x, solver);
    this->cell_cell_signalling(params);
    this->intracellular_dynamics(params);
  }
}

void Cell1DPhenotype::diffusion(
  const Parameters &params,
  Eigen::MatrixXd &b,
  Eigen::MatrixXd &x,
  solver &solver
) {
  // Fill b matrix
  for (std::size_t d_idx = 0; d_idx < this->diffusing_gene_ids.size(); d_idx++) {
    const auto &d = this->diffusing_gene_ids[d_idx];
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      b(n, d_idx) = this->protein_states[d][n];
    }
  }

  if (b.sum() > 1e-20) {
    x = solver.solve(b);

    // Copy result (x matrix) to protein states
    for (std::size_t d_idx = 0; d_idx < this->diffusing_gene_ids.size(); d_idx++) {
      const auto &d = this->diffusing_gene_ids[d_idx];
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        this->protein_states[d][n] = x(n, d_idx);
      }
    }
  }
}

void Cell1DPhenotype::cell_cell_signalling(const Parameters &params) {
  for (std::size_t d = 0; d < params.n_signal_gene_types; d++) {
    const std::size_t signal_corrected_id = d + params.n_diff_gene_types;
    const auto &protein_states = this->protein_states[signal_corrected_id];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->signal_states(d, n) = protein_states[n];
    }
  }

  this->signal_states *= this->signaling_matrix;
}

void Cell1DPhenotype::intracellular_dynamics(const Parameters &params) {
  static const std::size_t constitutive_gene_type = 0;

  double trscr;
  double trscr2;
  double from_protein_conc;
  double from_protein_conc2;
  double enhancer;

  // Reset protein translations
  this->transls = cells_concentrations(
    this->transls.size(),
    std::vector<double>(params.n_dev_cells, 0.0)
  );

  for (std::size_t gene_i = 0; gene_i < this->grn_pruned.vertices.size(); gene_i++) {
    const Vertex &v = this->grn_pruned.vertices[gene_i];

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      const bool is_constitutive_cell = n == 0;

      auto &transls_n_gene = this->transls[v.gene_id][n];
      auto &mrna_i = this->mrna_states[gene_i][n];
      auto &mrna_dt_i = this->mrna_states_dt[gene_i][n];

      // Constitutive gene expression (initial signal)
      if (is_constitutive_cell && v.gene_id == constitutive_gene_type) {
        mrna_i = 600.0;
        // Keep change in mRNA concentration 0 for constitutive genes
        // as we directly set it to the constant above
        mrna_dt_i = 0.0;

        transls_n_gene += mrna_i;

        continue;
      }

      trscr = 0.0;

      // Calculate the gene's transcriptional activity by integrating the
      // concentrations of proteins for which it has a TFBSs
      for (const auto &e : this->grn_pruned.edges[gene_i]) {
        // Unused edges are removed from the pruned GRN

        std::size_t protein_type = e.vertex_from.gene_id;
        if (is_signalling_gene_type(protein_type, params)) {
          from_protein_conc = this->signal_states(protein_type - params.n_diff_gene_types, n);
        } else {
          from_protein_conc = this->protein_states[protein_type][n];
        }

        from_protein_conc2 = from_protein_conc * from_protein_conc;
        trscr += e.weight * hill2(from_protein_conc2, e.binding_affinity2);
      }

      enhancer = 0.0;
      if (trscr > 0.0) {
        trscr2 = trscr * trscr;
        enhancer = v.max_expr * hill2(trscr2, 1.0);
      }

      // RK4 for mRNA derivative
      mrna_dt_i = math::rk4_birth_death(mrna_i, enhancer, v.decay_rate, params.dt);

      // Also sum all the mRNA concentrations to the correct protein type.
      // To be used in protein translation integration
      transls_n_gene += mrna_i;
    }
  }

  // Update protein states (translation and decay)
  // Iter over all proteins
  for (std::size_t p = 0; p < params.n_gene_types; p++) {
    // Iter over all cells
    // std::transform(
    //   this->protein_states[p].cbegin(),
    //   this->protein_states[p].cend(),
    //   this->transls[p].cbegin(),
    //   this->protein_states[p].begin(),
    //   [&params](double protein_state, double transls) {
    //     return protein_state + math::rk4_birth_death(
    //       protein_state,
    //       transls,
    //       params.protein_decay,
    //       params.dt
    //     );
    //   }
    // );
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->protein_states[p][n] += math::rk4_birth_death(
        this->protein_states[p][n],
        this->transls[p][n],
        params.protein_decay,
        params.dt
      );
    }
  }

  // Finally, update mRNA states
  // Iter over all mRNAs
  for (std::size_t m = 0; m < this->mrna_states.size(); m++) {
    // Iter over all cells
    std::transform(
      this->mrna_states[m].cbegin(),
      this->mrna_states[m].cend(),
      this->mrna_states_dt[m].cbegin(),
      this->mrna_states[m].begin(),
      std::plus<>{}
    );
    // for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    //   this->mrna_states[m][n] += this->mrna_states_dt[m][n];
    // }
  }
}

void Cell1DPhenotype::init_neighbours_map(const Parameters &params) {
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    if (n != 0) {
      this->neighbours_map[n].push_back(n - 1);
    }

    if (n != params.n_dev_cells - 1) {
      this->neighbours_map[n].push_back(n + 1);
    }
  }
}

void Cell1DPhenotype::init_diffusion_laplacian(const Parameters &params) {
  // TODO: cache these matrices ?
  this->diffusion_laplacian.resize(params.n_dev_cells, params.n_dev_cells);
  // 7 = estimated number of non-zero enties per column
  this->diffusion_laplacian.reserve(Eigen::VectorXi::Constant(params.n_dev_cells, 7));

  double D;
  double Dc;
  double Dnb;

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    this->diffusion_laplacian.insert(n, n) = 1;
  }

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    for (const auto &nb : this->neighbours_map[n]) {
      if (nb > n) {
        D = params.diffusion_coeff * params.dt;
        Dc = D;
        Dnb = D;

        this->diffusion_laplacian.insert(n, nb) = -Dc;
        this->diffusion_laplacian.insert(nb, n) = -Dnb;
        this->diffusion_laplacian.coeffRef(n, n) += Dc;
        this->diffusion_laplacian.coeffRef(nb, nb) += Dnb;
      }
    }
  }

  this->diffusion_laplacian.makeCompressed();
}

void Cell1DPhenotype::init_signaling_matrix(const Parameters &params) {
  this->signaling_matrix.resize(params.n_dev_cells, params.n_dev_cells);
  // 7 = estimated number of non-zero enties per column
  this->signaling_matrix.reserve(Eigen::VectorXi::Constant(params.n_dev_cells, 7));

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    for (const auto &nb : this->neighbours_map[n]) {
      if (nb > n) {
        this->signaling_matrix.insert(n, nb) = 1;
        this->signaling_matrix.insert(nb, n) = 1;
      }
    }
  }

  this->signaling_matrix.makeCompressed();
}

void Cell1DPhenotype::get_diffusing_gene_ids(const LinearGenome &genome, const Parameters &params) {
  for (const auto &gene : genome.chromosome) {
    if (gene.id >= 0 && gene.id < params.n_diff_gene_types) {
      this->diffusing_gene_ids.push_back(gene.id);
    }
  }
}

bool is_signalling_gene_type(std::size_t gene_type, const Parameters &params) {
  std::int8_t mini = params.n_diff_gene_types;
  std::int8_t maxi = mini + params.n_signal_gene_types - 1;

  // Sneaky efficient interval check.
  // Checks if mini <= protein_type <= maxi, i.e. if the gene is a signalling gene.
  return (std::uint8_t)((std::int8_t)gene_type - mini) <= (std::uint8_t)(maxi - mini);
}

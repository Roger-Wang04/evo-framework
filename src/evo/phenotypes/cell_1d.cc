#include "evo/phenotypes/cell_1d.hh"
#include "evo/parameters.hh"

void Cell1DPhenotype::init(const Parameters &params) {
  this->fitness = -1.0;
}

void Cell1DPhenotype::from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng) {
  this->grn.from_genome(genotype);

  this->mrna_states = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(genotype.n_genes)
  );
  this->mrna_states_dt = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(genotype.n_genes)
  );
  this->protein_states = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(genotype.n_genes)
  );
  this->signal_states = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(params.n_signal_gene_types)
  );
  this->transls = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(params.n_gene_types)
  );
  this->neighbours_map = std::vector<std::vector<std::size_t>>(params.n_dev_cells);
}

void Cell1DPhenotype::determine_fitness(const Parameters &params) {
  this->develop(params);
  this->fitness = this->grn.vertices.size();
}

void Cell1DPhenotype::develop(const Parameters &params) {
  this->init_neighbours_map(params);
  this->init_diffusion_laplacian(params);

  Eigen::SparseLU<Eigen::SparseMatrix<double, Eigen::ColMajor>> solver;
  solver.analyzePattern(this->diffusion_laplacian);
  solver.factorize(this->diffusion_laplacian);

  Eigen::VectorXd x(params.n_dev_cells), b(params.n_dev_cells);

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
    this->diffusion(params, b, x, solver);
    this->cell_cell_signalling(params);
    this->intracellular_dynamics(params);
  }
}

void Cell1DPhenotype::diffusion(
  const Parameters &params,
  Eigen::VectorXd &b,
  Eigen::VectorXd &x,
  solver &solver
) {
  for (std::size_t d = 0; d < params.n_diff_gene_types; d++) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      b[n] = this->protein_states[n][d];
    }

    x = solver.solve(b);

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      this->protein_states[n][d] = x[n];
    }
  }
}

void Cell1DPhenotype::cell_cell_signalling(const Parameters &params) {
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    // Loop through the neighbours of this cell and retrieve the state of
    // the signalling gene
    for (const auto &nb : this->neighbours_map[n]) {
      const auto &protein_states_neighbour = this->protein_states[nb];

      for (std::size_t d = 0; d < params.n_signal_gene_types; d++) {
        const std::size_t signal_corrected_id = d + params.n_diff_gene_types;

        this->signal_states[n][d] += protein_states_neighbour[signal_corrected_id];
      }
    }
  }
}

void Cell1DPhenotype::intracellular_dynamics(const Parameters &params) {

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
  this->diffusion_laplacian.resize(params.n_dev_cells, params.n_dev_cells);
  // 7 = estimated number of non-zero enties per column
  this->diffusion_laplacian.reserve(Eigen::VectorXi::Constant(params.n_dev_cells, 7));

  double D;
  double Dc;
  double Dnb;

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    this->diffusion_laplacian.insert(n, n) = 1;

    for (const auto &nb : this->neighbours_map[n]) {
      if (nb > n) {
        D = params.diffusion_coeff;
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

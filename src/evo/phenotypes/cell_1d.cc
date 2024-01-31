#include "evo/phenotypes/cell_1d.hh"
#include "evo/parameters.hh"

#include <loguru.hpp>

void Cell1DPhenotype::pre_run(const Parameters &params) {
  LOG_F(INFO, "cell1dphenotype pre_run!");
}

void Cell1DPhenotype::init(const Parameters &params) {
  this->fitness = -1.0;
}

void Cell1DPhenotype::from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng) {
  this->grn.from_genome(genotype);

  this->mrna_states = cells_concentrations(
    genotype.n_genes,
    std::vector<double>(params.n_dev_cells)
  );
  this->mrna_states_dt = cells_concentrations(
    genotype.n_genes,
    std::vector<double>(params.n_dev_cells)
  );
  this->protein_states = cells_concentrations(
    genotype.n_genes,
    std::vector<double>(params.n_dev_cells)
  );
  this->signal_states = cells_concentrations(
    params.n_signal_gene_types,
    std::vector<double>(params.n_dev_cells)
  );
  this->transls = cells_concentrations(
    params.n_gene_types,
    std::vector<double>(params.n_dev_cells)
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

  solver solver;
  solver.analyzePattern(this->diffusion_laplacian);
  solver.factorize(this->diffusion_laplacian);

  Eigen::MatrixXd x(params.n_dev_cells, params.n_diff_gene_types);
  Eigen::MatrixXd b(params.n_dev_cells, params.n_diff_gene_types);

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
  for (std::size_t d = 0; d < params.n_diff_gene_types; d++) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      b(n, d) = this->protein_states[d][n];
    }
  }

  if (b.sum() > 1e-20) {
    x = solver.solve(b);

    // Copy result (x matrix) to protein states
    for (std::size_t d = 0; d < params.n_diff_gene_types; d++) {
      for (std::size_t n = 0; n < params.n_dev_cells; n++) {
        this->protein_states[d][n] = x(n, d);
      }
    }
  }
}

void Cell1DPhenotype::cell_cell_signalling(const Parameters &params) {
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    // Loop through the neighbours of this cell and retrieve the state of
    // the signalling gene
    for (const auto &nb : this->neighbours_map[n]) {
      for (std::size_t d = 0; d < params.n_signal_gene_types; d++) {
        const std::size_t signal_corrected_id = d + params.n_diff_gene_types;

        this->signal_states[d][n] +=
          this->protein_states[signal_corrected_id][signal_corrected_id];
      }
    }
  }
}

void Cell1DPhenotype::intracellular_dynamics(const Parameters &params) {
  // TODO: Pjotr's efficient implementation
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

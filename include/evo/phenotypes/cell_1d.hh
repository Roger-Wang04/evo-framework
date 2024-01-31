#pragma once

#include "thirdparty/Eigen/Eigen"
#include "evo/genotypes/grn.hh"
#include "evo/gpm.hh"
#include <iostream>

typedef Eigen::SparseMatrix<double> sparse_matrix;
typedef Eigen::SparseLU<sparse_matrix> solver;

class Cell1DPhenotype : public gpm::Phenotype<LinearGenome> {
public:
  GRN grn;

  Cell1DPhenotype() {}

  static void pre_run(const Parameters &params);
  void init(const Parameters &params);
  void from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng);
  void determine_fitness(const Parameters &params);

private:
  typedef std::vector<std::vector<double>> cells_concentrations;

  cells_concentrations mrna_states;
  cells_concentrations mrna_states_dt;
  cells_concentrations protein_states;
  cells_concentrations signal_states;
  // Sums of mRNA concentrations used for translation in protein integration
  cells_concentrations transls;

  std::vector<std::vector<std::size_t>> neighbours_map;

  // Diffusion matrix
  sparse_matrix diffusion_laplacian;

  void develop(const Parameters &params);
  void diffusion(const Parameters &params, Eigen::MatrixXd &b, Eigen::MatrixXd &x, solver &solver);
  void cell_cell_signalling(const Parameters &params);
  void intracellular_dynamics(const Parameters &params);
  void init_neighbours_map(const Parameters &params);
  void init_diffusion_laplacian(const Parameters &params);
};

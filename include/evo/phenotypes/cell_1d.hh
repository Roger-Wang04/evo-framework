#pragma once

#include "thirdparty/Eigen/Eigen"
#include "evo/genotypes/grn.hh"
#include "evo/gpm.hh"

#include <iostream>
#include <thirdparty/json.hpp>
#include <set>

typedef Eigen::SparseMatrix<double> sparse_matrix;
typedef Eigen::SparseLU<sparse_matrix> solver;

class Cell1DPhenotype : public gpm::Phenotype<LinearGenome> {
private:
  typedef std::vector<double> cells_concentrations;

  std::size_t n_cells;

  cells_concentrations mrna_states;
  cells_concentrations mrna_states_dt;
  cells_concentrations protein_states;
  Eigen::MatrixXd signal_states;
  // Sums of mRNA concentrations used for translation in protein integration
  cells_concentrations transls;

  std::set<std::size_t> diffusing_gene_ids;
  std::vector<std::vector<std::size_t>> neighbours_map;

  // Diffusion matrix
  sparse_matrix diffusion_laplacian;
  // Cell-cell signalling matrix
  sparse_matrix signaling_matrix;

  std::unordered_set<std::size_t> unique_gene_ids;

  std::vector<std::size_t> genes_n_tfbs;
  std::vector<std::size_t> gene_types;
  std::vector<double> genes_max_exprs;
  std::vector<double> genes_decay_rates;

  std::vector<std::size_t> tfbs_types;
  std::vector<double> tfbs_weights;
  std::vector<double> tfbs_binding_affinities2;

  void develop(const Parameters &params);
  void diffusion(const Parameters &params, Eigen::MatrixXd &b, Eigen::MatrixXd &x, solver &solver);
  void cell_cell_signalling(const Parameters &params);
  void intracellular_dynamics(const Parameters &params);
  void init_neighbours_map(const Parameters &params);
  void init_diffusion_laplacian(const Parameters &params);
  void init_signaling_matrix(const Parameters &params);
  void map_genes_and_tfbs(const LinearGenome &genotype);
  void get_diffusing_gene_ids(const LinearGenome &genotype, const Parameters &params);

public:
  GRN grn;

  Cell1DPhenotype() {}

  static void pre_run(const Parameters &params);
  void init(const Parameters &params);
  void from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng);
  void determine_fitness(const Parameters &params);
  inline std::size_t idx(std::size_t i, std::size_t j) { return i*this->n_cells + j; }

  // Serialization
  NLOHMANN_DEFINE_TYPE_INTRUSIVE(
    Cell1DPhenotype,
    protein_states,
    grn,
    fitness
  )
};

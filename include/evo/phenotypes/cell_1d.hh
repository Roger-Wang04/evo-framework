#pragma once

#include "thirdparty/Eigen/Eigen"
#include "evo/genotypes/grn.hh"
#include "evo/gpm.hh"

#include <iostream>
#include <thirdparty/json.hpp>
#include <set>

typedef Eigen::SparseMatrix<double> sparse_matrix;
typedef Eigen::SparseLU<sparse_matrix> solver;

class Cell1DPhenotype {
public:
  typedef LinearGenome Genotype;

  typedef std::vector<std::vector<double>> cells_concentrations;

  double fitness;
  GRN grn;

  Cell1DPhenotype() {}

  static void pre_run(const Parameters &params);
  void init(const Parameters &params);
  void from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng);
  void determine_fitness(const Parameters &params);

  // Serialization
  NLOHMANN_DEFINE_TYPE_INTRUSIVE(
    Cell1DPhenotype,
    protein_states,
    grn,
    fitness
  )

private:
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
  sparse_matrix signalling_matrix;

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
  void init_signalling_matrix(const Parameters &params);
  void map_genes_and_tfbs(const Genotype &genotype);
  void get_diffusing_gene_ids(const Genotype &genotype, const Parameters &params);
};

static_assert(gpm::Phenotype<Cell1DPhenotype, Cell1DPhenotype::Genotype>);

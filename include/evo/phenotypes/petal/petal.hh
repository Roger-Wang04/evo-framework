#pragma once

#include "evo/phenotypes/petal/morphology.hh"
#include "thirdparty/Eigen/Eigen"
#include "evo/genotypes/grn.hh"
#include "evo/gpm.hh"

#include <iostream>
#include <thirdparty/json.hpp>
#include <set>

typedef Eigen::SparseLU<sparse_matrix> solver;

class PetalPhenotype : public gpm::Phenotype<LinearGenome> {
private:
  typedef std::vector<std::vector<double>> cells_concentrations;

  cells_concentrations mrna_states;
  cells_concentrations mrna_states_dt;
  cells_concentrations protein_states;
  std::vector<double> pigment_states;
  Eigen::MatrixXd signal_states;
  // Sums of mRNA concentrations used for translation in protein integration
  cells_concentrations transls;

  std::size_t morphology_id;
  const Morphology *morphology; // observing pointer
  std::unordered_map<int, double> bullseye_targets;

  std::set<std::size_t> diffusing_gene_ids;

  std::unordered_set<std::size_t> constitutive_cells;
  std::unordered_set<std::size_t> unique_gene_ids;

  std::vector<std::size_t> genes_n_tfbs;
  std::vector<std::size_t> gene_types;
  std::vector<double> genes_max_exprs;
  std::vector<double> genes_decay_rates;

  std::vector<std::size_t> tfbs_types;
  std::vector<double> tfbs_weights;
  std::vector<double> tfbs_binding_affinities2;

  void diffusion(const Parameters &params, Eigen::MatrixXd &b, Eigen::MatrixXd &x, solver &solver);
  void cell_cell_signalling(const Parameters &params);
  void intracellular_dynamics(const Parameters &params);
  void map_genes_and_tfbs(const LinearGenome &genotype);
  void get_diffusing_gene_ids(const LinearGenome &genotype, const Parameters &params);

  // Fitness related functions
  std::tuple<double, double> current_fitness(const Parameters &params) const;
  void determine_bullseye_targets(const Parameters &params);
  std::tuple<double, double> determine_ellipse(const Parameters &params) const;

public:
  GRN grn;

  PetalPhenotype() {}

  static void pre_run(const Parameters &params);
  void init(const Parameters &params);
  void from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng);
  void determine_fitness(const Parameters &params);

  // Serialization
  NLOHMANN_DEFINE_TYPE_INTRUSIVE(
    PetalPhenotype,
    protein_states,
    pigment_states,
    grn,
    fitness,
    morphology_id
  )
};

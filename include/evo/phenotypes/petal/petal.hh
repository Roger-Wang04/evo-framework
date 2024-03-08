#pragma once

#include <iostream>
#include <set>
#include <thirdparty/json.hpp>

#include "evo/genotypes/grn.hh"
#include "evo/gpm.hh"
#include "evo/phenotypes/petal/morphology.hh"

class PetalPhenotype {
 public:
  using Genotype = LinearGenome;
  using Solver = Eigen::SparseLU<SparseMatrix>;
  using CellsConcentrations = std::vector<std::vector<double>>;

  CellsConcentrations mrna_states;
  CellsConcentrations protein_states;
  std::vector<double> pigment_states;

  double fitness{-1.0};
  GRN grn;
  std::size_t morphology_id;
  Morphology morphology;

  std::vector<std::size_t> diffusing_gene_ids;

  PetalPhenotype() = default;

  static void pre_run(const Parameters &params);
  void from_genotype(const Genotype &genotype, const Parameters &params,
                     rng::RNG &rng);
  void determine_fitness(const Parameters &params);
  json json_verbose() const;

  void reset(const Genotype &genotype, const Parameters &params);
  void set_morphology(std::size_t id, const Parameters &params);
  void configure_solver(Solver &solver);
  void diffusion(const Parameters &params, Eigen::MatrixXd &b,
                 const Solver &solver);
  void cell_cell_signalling(const Parameters &params);
  void intracellular_dynamics(const Parameters &params);
  void update_mrna_states(const Parameters &params);
  void update_protein_states_without_dimers(const Parameters &params);
#ifdef USE_DIMERS
  void update_protein_states_with_dimers(const Parameters &params);
  std::unordered_map<std::size_t, std::vector<double>> get_dimer_fluxes(
      const Parameters &params);
#endif

 private:
  CellsConcentrations mrna_states_dt;
  CellsConcentrations signal_states;
  // Sums of mRNA concentrations used for translation in protein integration
  CellsConcentrations transls;

  std::unordered_map<int, double> bullseye_targets;

  std::unordered_set<std::size_t> constitutive_cells;
  std::unordered_set<std::size_t> unique_gene_ids;

  std::vector<std::size_t> genes_n_tfbs;
  std::vector<std::size_t> gene_types;
  std::vector<double> genes_max_exprs;
  std::vector<double> genes_decay_rates;
#ifdef USE_DIMERS
  std::unordered_map<std::size_t, std::pair<double, double>> dimer_ks;
  std::unordered_set<std::size_t> monomer_gene_ids;
#endif

  std::vector<std::size_t> tfbs_types;
  std::vector<double> tfbs_weights;
  std::vector<double> tfbs_binding_affinities2;

  void map_genes_and_tfbs(const Genotype &genotype, const Parameters &params);
  void get_diffusing_gene_ids(const Genotype &genotype,
                              const Parameters &params);

  // Fitness related functions
  std::tuple<double, double> current_fitness(const Parameters &params) const;
  void determine_bullseye_targets(const Parameters &params);
  std::tuple<double, double> determine_ellipse(const Parameters &params) const;
};

// Serialization
// NOTE: this is the non-verbose serialization of this phenotype that is stored
// for every agent in the population, so the actual phenotype is not included
// to save storage. Serialization through the `json_verbose` function is used to
// save the actual phenotype data for only the best agent in a population.
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(PetalPhenotype, fitness, morphology_id)

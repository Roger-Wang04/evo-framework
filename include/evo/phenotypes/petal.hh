#pragma once

#include <iostream>
#include <set>
#include <thirdparty/json.hpp>

#include "evo/genotypes/linear_genome.hh"
#include "evo/gpm.hh"
#include "evo/phenotypes/morphology.hh"

// Comment/uncomment this preprocessor define to disable/enable pigments,
// respectively
// #define USE_PIGMENT

class PetalPhenotype {
 public:
  using Genotype = LinearGenome;
  using Solver = Eigen::SparseLU<SparseMatrix>;
  using CellsConcentrations = std::vector<std::vector<double>>;

  double fitness{-1.0};
  std::tuple<double, double> bullseye_proportions{-1.0, -1.0};
  std::size_t morphology_id;
  Morphology morphology;

  CellsConcentrations mrna_states;
  CellsConcentrations protein_states;
#ifdef USE_PIGMENT
  std::vector<double> antho_pigments;
  std::vector<double> flavo_pigments;
  std::vector<double> substrate;
#endif

  std::vector<std::size_t> diffusing_gene_ids;

  PetalPhenotype() = default;

  PetalPhenotype(const Genotype &genotype, const Parameters &params,
                 rng::RNG &rng);
  static void pre_run(const Parameters &params);
  void determine_fitness(const Parameters &params);
  void set_initial_gene_states(const Parameters &params);
  json json_verbose() const;

  void reset(const Genotype &genotype, const Parameters &params);
  void set_morphology(std::size_t id, const Parameters &params);
  void configure_solver(Solver &solver);
  void diffusion(const Parameters &params, Eigen::MatrixXd &b,
                 const Solver &solver);
  void cell_cell_signalling(const Parameters &params);
  void intracellular_dynamics(const Parameters &params);
  void set_constitutive_gene_states(std::size_t gene_i,
                                    const Parameters &params);
  void prepare_rk_mrna_protein_states(const CellsConcentrations &mrna_ks,
                                      const CellsConcentrations &protein_ks,
                                      double mult, const Parameters &params);
  void mrna_protein_rk_step(CellsConcentrations &k_mrnas,
                            CellsConcentrations &k_proteins,
                            const Parameters &params);
  double get_gene_transcription(std::size_t gene_i, std::size_t n,
                                std::size_t tfbs_offset) const;
  double dmrna_dt(std::size_t gene_i, std::size_t n,
                  std::size_t tfbs_offset) const;
  double dprotein_dt(std::size_t protein_i, std::size_t n,
                     const Parameters &params) const;
#ifdef USE_PIGMENT
  void prepare_rk_pigment_states(const std::vector<double> &antho_ks,
                                 std::vector<double> &flavo_ks, double mult,
                                 const Parameters &params);
  void pigment_rk_step(std::vector<double> &k_anthos,
                       std::vector<double> &k_flavos, const Parameters &params);
  double da_dt(std::size_t n, const Parameters &params) const;
  double df_dt(std::size_t n, const Parameters &params) const;
#endif

  // For Runge-Kutta integration
  CellsConcentrations mrna_states_k;
  CellsConcentrations protein_states_k;

  CellsConcentrations k1_mrnas;
  CellsConcentrations k1_proteins;
  CellsConcentrations k2_mrnas;
  CellsConcentrations k2_proteins;

#ifdef USE_PIGMENT
  std::vector<double> substrate_k;

  std::vector<double> k1_anthos;
  std::vector<double> k1_flavos;
  std::vector<double> k2_anthos;
  std::vector<double> k2_flavos;
#endif

  std::unordered_map<int, std::tuple<double, double>> bullseye_targets;

  std::vector<std::tuple<std::size_t, double>> constitutive_cells;
  std::vector<std::size_t> unique_gene_ids;
  std::unordered_map<std::size_t, std::vector<std::size_t>> gene_type_copy_idxs;

  std::vector<std::size_t> genes_n_tfbs;
  std::vector<std::size_t> gene_types;
  std::vector<double> genes_max_exprs;
  std::vector<double> genes_decay_rates;
  std::vector<std::size_t> tfbs_types;
  std::vector<double> tfbs_weights;
  std::vector<double> tfbs_binding_affinities2;
#ifdef USE_DIMERS
  std::unordered_map<std::size_t, std::pair<double, double>> dimer_ks;

  double heterodimer_change(double a, double b, double ab, double k_eq) const;
#endif

  void map_genes_and_tfbs(const Genotype &genotype, const Parameters &params);
  void get_diffusing_gene_ids(const Genotype &genotype,
                              const Parameters &params);

  // Fitness related functions
  std::tuple<double, double> current_fitness(const Parameters &params) const;
  void determine_bullseye_targets(const Parameters &params);
  std::tuple<double, double> determine_ellipse(const Parameters &params) const;
};

// PetalPhenotype serialization functions
// NOTE: this is the non-verbose serialization of this phenotype that is stored
// for every agent in the population, so the actual phenotype is not included
// to save storage. Serialization through the `json_verbose` function is used to
// save the actual phenotype data for only the best agent in a population.
inline void to_json(json &j, const PetalPhenotype &petal) {
  j = json{
    {"fitness", petal.fitness},
    {"morphology_id", petal.morphology_id},
    // Rename bullseye_proportions to save storage space
    {"bp", petal.bullseye_proportions}
  };
}

inline void from_json(const json &j, PetalPhenotype &petal) {
  j.at("fitness").get_to(petal.fitness);
  j.at("morphology_id").get_to(petal.morphology_id);
  // `bullseye_proportions` gets recalculated and overwritten during development,
  // but deserializing this is useful for analysis
  j.at("bp").get_to(petal.bullseye_proportions);
}

#pragma once

#include <thirdparty/json.hpp>

#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/morphology.hh"
#include "evo/rng.hh"

class Petal1DPhenotype {
 public:
  using Genotype = LinearGenome;
  using Solver = Eigen::SparseLU<SparseMatrix>;
  using CellsConcentrations = std::vector<std::vector<double>>;

  double fitness{-1.0};
  double nectar{-1.0};
  Morphology morphology;

  CellsConcentrations mrna_states;
  CellsConcentrations protein_states;

  std::vector<std::size_t> diffusing_gene_ids;

  Petal1DPhenotype() = default;

  Petal1DPhenotype(const Genotype &genotype, const Parameters &params,
                   rng::RNG &rng);
  static void pre_run(const Parameters &params);
  static void pre_run_thread(const Parameters &params);
  void determine_fitness(const Parameters &params, rng::RNG &rng);
  void set_morphology(const Parameters &params);
  void set_initial_gene_states(const Parameters &params);
  json json_verbose() const;

  void calculate_nectar(const Parameters &params);
  json get_nectar_and_pattern() const;

  void reset(const Genotype &genotype, const Parameters &params);
  void configure_solver(Solver &solver);
  void diffusion(const Parameters &params, Eigen::MatrixXd &b,
                 const Solver &solver);
  void cell_cell_signalling(const Parameters &params);
  void intracellular_dynamics(const Parameters &params);
  void prepare_rk_mrna_protein_states(const CellsConcentrations &mrna_ks,
                                      const CellsConcentrations &protein_ks,
                                      double mult, const Parameters &params);
  void mrna_protein_rk_step(CellsConcentrations &k_mrnas,
                            CellsConcentrations &k_proteins,
                            const Parameters &params);
  void set_constitutive_gene_states(std::size_t gene_i,
                                    const Parameters &params);
  double get_tfbs_activity(std::size_t tfbs_offset, std::size_t n) const;
  double get_gene_transcription(std::size_t gene_i, std::size_t n,
                                std::size_t tfbs_offset) const;

  // mRNA differential equation
  double dmrna_dt_enhancer(std::size_t gene_i, std::size_t n,
                           std::size_t tfbs_offset) const;
  double dmrna_dt_decay(std::size_t gene_i, std::size_t n) const;
  double dmrna_dt(std::size_t gene_i, std::size_t n,
                  std::size_t tfbs_offset) const;

  // Protein differential equation
  double dprotein_dt_translation(const std::vector<std::size_t> &gene_copies,
                                 std::size_t n) const;
  double dprotein_dt_decay(std::size_t gene_id, std::size_t n,
                           const Parameters &params) const;
  double dprotein_dt(std::size_t protein_i,
                     const std::vector<std::size_t> &gene_copies, std::size_t n,
                     const Parameters &params) const;

  // Runge-Kutta integration variables
  // mRNA and protein values at various sampled value
  CellsConcentrations mrna_states_k;
  CellsConcentrations protein_states_k;

  // mRNA and protein slopes at beginning (k1) and midpoint (k2) of interval
  CellsConcentrations k1_mrnas;
  CellsConcentrations k1_proteins;
  CellsConcentrations k2_mrnas;
  CellsConcentrations k2_proteins;

  std::vector<std::tuple<std::size_t, double>> constitutive_cells;
  std::vector<std::size_t> unique_gene_ids;
  std::vector<std::vector<std::size_t>> gene_type_copy_idxs;

  std::vector<std::size_t> genes_n_tfbs;
  std::vector<std::size_t> gene_types;
  std::vector<double> genes_max_exprs;
  std::vector<double> genes_decay_rates;
  std::vector<std::size_t> tfbs_types;
  std::vector<double> tfbs_weights;
  std::vector<double> tfbs_binding_affinities2;

  void map_genes_and_tfbs(const Genotype &genotype, const Parameters &params);
  void get_diffusing_gene_ids(const Genotype &genotype,
                              const Parameters &params);
};

// PetalPhenotype serialization functions
// NOTE: this is the non-verbose serialization of this phenotype that is stored
// for every agent in the population, so the actual phenotype is not included
// to save storage. Serialization through the `json_verbose` function is used to
// save the actual phenotype data for only the best agent in a population.
inline void to_json(json &j, const Petal1DPhenotype &petal) {
  j = json{
    {"fitness", petal.fitness}
  };
}

inline void from_json(const json &j, Petal1DPhenotype &petal) {
  j.at("fitness").get_to(petal.fitness);
}

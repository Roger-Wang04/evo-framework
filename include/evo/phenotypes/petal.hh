#pragma once

#include <thirdparty/json.hpp>

#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/morphology.hh"
#include "evo/rng.hh"
#include "thirdparty/vectorclass/vectormath_exp.h"
#include "thirdparty/vectorclass/vectormath_trig.h"

// Comment/uncomment this preprocessor define to disable/enable dimers,
// respectively
// #define USE_DIMERS

// Comment/uncomment this preprocessor define to disable/enable pigments,
// respectively
// #define USE_PIGMENT

// Comment/uncomment this preprocessor define to disable/enable stochastic
// gene expression, respectively
// #define USE_STOCHASTIC_DIFF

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
  static void pre_run_thread(const Parameters &params);
  void determine_fitness(const Parameters &params, rng::RNG &rng);
  void set_initial_gene_states(const Parameters &params);
  json json_verbose() const;

  void reset(const Genotype &genotype, const Parameters &params);
  void set_morphology(std::size_t id, const Parameters &params);
  void configure_solver(Solver &solver);
  void diffusion(const Parameters &params, Eigen::MatrixXd &b,
                 const Solver &solver);
  void cell_cell_signalling(const Parameters &params);
  void prepare_genes_transcription_activity(const Parameters &params);
  void intracellular_dynamics(const Parameters &params);
  void prepare_rk_mrna_protein_states(const CellsConcentrations &mrna_ks,
                                      const CellsConcentrations &protein_ks,
                                      double mult, const Parameters &params);
  void mrna_protein_rk_step(CellsConcentrations &k_mrnas,
                            CellsConcentrations &k_proteins,
                            const Parameters &params);
#ifdef USE_STOCHASTIC_DIFF
  void intracellular_dynamics_stoch(const Parameters &params, rng::RNG &rng);
  void generate_intracellular_random_numbers(const Parameters &params,
                                             rng::RNG &rng);
  void prepare_rk_mrna_protein_states_stoch(
      const CellsConcentrations &mrna_ks, const CellsConcentrations &protein_ks,
      const CellsConcentrations &mrna_Gs, const CellsConcentrations &protein_Gs,
      double mult, const Parameters &params);
  void mrna_protein_rk_step_stoch(CellsConcentrations &k_mrnas,
                                  CellsConcentrations &k_proteins,
                                  CellsConcentrations &mrna_Gs,
                                  CellsConcentrations &protein_Gs,
                                  const Parameters &params);

  // Stochastic part of the mRNA differential equation
  double dmrna_dt_stoch_G(double enhancer, double decay, double W1,
                          double W2) const;
  // Stochastic part of the protein differential equation
  double dprotein_dt_stoch_G(double enhancer, double decay, double W1,
                             double W2) const;
#endif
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
  CellsConcentrations mrna_transcr_activity_k;
  CellsConcentrations mrna_states_k;
  CellsConcentrations protein_states_k;

  // mRNA and protein slopes at beginning (k1) and midpoint (k2) of interval
  CellsConcentrations k1_mrnas;
  CellsConcentrations k1_proteins;
  CellsConcentrations k2_mrnas;
  CellsConcentrations k2_proteins;

#ifdef USE_STOCHASTIC_DIFF
  CellsConcentrations G1_mrnas;
  CellsConcentrations G1_proteins;
  CellsConcentrations G2_mrnas;
  CellsConcentrations G2_proteins;

  // Random numbers
  std::vector<std::vector<double>> Ws_mrna;
  std::vector<std::vector<double>> Ws_protein;
#endif

#ifdef USE_PIGMENT
  std::vector<double> substrate_k;

  std::vector<double> k1_anthos;
  std::vector<double> k1_flavos;
  std::vector<double> k2_anthos;
  std::vector<double> k2_flavos;

  void update_pigment_states(const Parameters &params);
  void prepare_rk_pigment_states(const std::vector<double> &antho_ks,
                                 std::vector<double> &flavo_ks, double mult,
                                 const Parameters &params);
  void pigment_rk_step(std::vector<double> &k_anthos,
                       std::vector<double> &k_flavos, const Parameters &params);
  double da_dt(std::size_t n, const Parameters &params) const;
  double df_dt(std::size_t n, const Parameters &params) const;
#endif

#ifdef USE_DIMERS
  std::unordered_map<std::size_t, std::pair<double, double>> dimer_ks;

  void update_dimer_states(const Parameters &params);
  double heterodimer_change(double a, double b, double ab, double k_eq) const;
#endif

  std::unordered_map<int, std::tuple<double, double>> bullseye_targets;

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

  std::vector<std::vector<std::size_t>> protein_tfbs_assoc_genes;
  std::vector<std::vector<std::size_t>> protein_tfbs_idxs_assoc_genes;

  void map_genes_and_tfbs(const Genotype &genotype, const Parameters &params);
  void get_diffusing_gene_ids(const Genotype &genotype,
                              const Parameters &params);

  // Fitness related functions
  double current_fitness(const Parameters &params) const;
  void determine_bullseye_targets(const Parameters &params);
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
  // `bullseye_proportions` gets recalculated and overwritten during
  // development, but deserializing this is useful for analysis
  j.at("bp").get_to(petal.bullseye_proportions);
}

const rng::Xoshiro256PlusPlus::simd_double_type TWOPI(2.0 * M_PI);
const rng::Xoshiro256PlusPlus::simd_double_type MINUSTWOS(-2.0);

/**
 * @brief Use the Box–Muller transform to generate 8 normally distributed
 * random numbers from 8 uniformly  (0, 1) distributed random numbers.
 * Note that the new, normally distributed, random numbers are written to the
 * uniform random number registers passed as arguments, overwriting the uniform
 * random numbers.
 *
 * @param rands1 First SIMD register of uniform random numbers in (0, 1)
 * @param rands2 Second SIMD register of uniform random numbers in (0, 1)
 * @param std Standard deviation of normal distribution (mean = 0 is assumed)
 */
template <class T>
inline void generate_wiener_random(T &rands1, T &rands2, const T std) {
  const T radius = std * sqrt(MINUSTWOS * log(rands1));
  const T theta = TWOPI * rands2;
  T costheta;
  const T sintheta = sincos(&costheta, theta);

  rands1 = radius * costheta;
  rands2 = radius * sintheta;
}

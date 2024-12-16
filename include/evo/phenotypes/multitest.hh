#pragma once

#include <thirdparty/json.hpp>

#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/petal.hh"

class MultiTestPhenotype {
 public:
  using Genotype = LinearGenome;
  static const std::size_t N_OBJECTIVES = 2;

  MultiTestPhenotype() {}

  MultiTestPhenotype(const Genotype &, const Parameters &, rng::RNG &);
  static void pre_run(const Parameters &);
  static void pre_run_thread(const Parameters &);
  void determine_fitness(const Parameters &, rng::RNG &);
  json json_verbose() const;

  double determine_fitness_a(const Parameters &, rng::RNG &);
  double determine_fitness_b(const Parameters &, rng::RNG &);
  void determine_stripe_wavelength_and_offset(const Parameters &params);
  double stripe_fitness(const Parameters &params, std::size_t wavelength,
                        std::size_t offset);

  std::array<double, N_OBJECTIVES> fitness{-1.0, -1.0};
  std::array<PetalPhenotype, N_OBJECTIVES> phenotypes;
  std::size_t optimal_stripe_wavelength{0};
  std::size_t optimal_stripe_offset{0};
};

// Serialization functions
inline void to_json(json &j, const MultiTestPhenotype &pheno) {
  j = json{{"fitness", pheno.fitness},
           {"morphology_id", pheno.phenotypes[0].morphology_id}};
}

inline void from_json(const json &j, MultiTestPhenotype &pheno) {
  if (!j["fitness"].is_array()) {
    // We're loading a SingleObjectivePhenotype, load it as the first one
    from_json(j, pheno.phenotypes[0]);
    pheno.fitness[0] = pheno.phenotypes[0].fitness;
  } else {
    j.at("fitness").get_to(pheno.fitness);
    j.at("morphology_id").get_to(pheno.phenotypes[0].morphology_id);
    j.at("morphology_id").get_to(pheno.phenotypes[1].morphology_id);
  }
}

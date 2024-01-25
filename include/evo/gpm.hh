#pragma once

#include "rng.hh"
#include "parameters.hh"

class EvolvableGenotype {
public:
  /**
   * @brief Create a random genome. This is called at the start to initialize the
   * population.
   *
   * @param params Parameters
   * @param rng Random number generator
   * @return New genotype
   */
  virtual void init_random(const Parameters &params, rng::RNG &rng) = 0;

  /**
   * @brief Mutate the genome. This is called after selection to seed the next
   * generation of individuals.
   *
   * @param params Parameters
   * @param rng Random number generator
   */
  virtual void mutate(const Parameters &params, rng::RNG &rng) = 0;
};

class Phenotype {
public:
  /**
   * @brief Initialize a new phenotype.
   *
   * @param params Parameters
   */
  void init(const Parameters &params);

  /**
   * @brief Map the genotype to its phenotype. This is called during evaluation before
   * determining the fitness.
   *
   * @param genotype Genotype of an individual
   * @param params Parameters
   * @param rng Randon number generator
   */
  void from_genotype(EvolvableGenotype &genotype, const Parameters &params, rng::RNG &rng);

  /**
   * @brief Calculate the fitness of an individual based on its phenotype.
   *
   * @param params Parameters
   */
  void determine_fitness(const Parameters &params);

  /**
   * @brief Get the phenotype's fitness.
   *
   * @return Fitness of the phenotype
   */
  double get_fitness();
};

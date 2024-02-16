#pragma once

#include <iostream>
#include <type_traits>

#include "rng.hh"
#include "parameters.hh"

namespace gpm {
class EvolvableGenotype {
public:
  /**
   * @brief Create a random genome. This is called at the start to initialize the
   * population.
   *
   * @param params Parameters
   * @param rng Random number generator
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

class PrunableGenotype {
public:
  /**
   * @brief Randomly mutate the genotype in an attempt to remove (prune) unnecessary
   * elements from the genotype.
   *
   * @param rng Random number generator
   */
  virtual void random_prune(rng::RNG &rng) = 0;
};

template<class G>
requires std::is_base_of_v<EvolvableGenotype, G>
class Phenotype {
public:
  double fitness = -1.0;

  /**
   * @brief Function that will be called before the evolutionary loop starts.
   * Things such as caches can be initialized within this function.
   * If not applicable, do not override this function.
   *
   * @param params Parameters
   */
  static void pre_run(const Parameters &) {}

  /**
   * @brief Initialize a new phenotype.
   *
   * @param params Parameters
   */
  virtual void init(const Parameters &params) = 0;

  /**
   * @brief Map the genotype to its phenotype. This is called during evaluation
   * before determining the fitness.
   *
   * @param genotype Genotype of an individual
   * @param params Parameters
   * @param rng Randon number generator
   */
  virtual void from_genotype(
    const G &genotype,
    const Parameters &params,
    rng::RNG &rng
  ) = 0;

  /**
   * @brief Calculate the fitness of an individual based on its phenotype.
   *
   * @param params Parameters
   */
  virtual void determine_fitness(const Parameters &params) = 0;
};

template<class G, class P>
concept GPM = std::is_base_of_v<EvolvableGenotype, G> &&
              std::is_base_of_v<Phenotype<G>, P>;

template<class G>
concept Prunable = std::is_base_of_v<PrunableGenotype, G>;
} // namespace grn

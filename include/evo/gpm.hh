#pragma once

#include <iostream>
#include <type_traits>

#include "rng.hh"
#include "parameters.hh"

namespace gpm {
template <class G>
concept EvolvableGenotype = requires(G genotype, const Parameters &params, rng::RNG &rng) {
  /**
   * @brief Create a random genome. This is called at the start to initialize the
   * population.
   *
   * @param params Parameters
   * @param rng Random number generator
   */
  { genotype.init_random(params, rng) } -> std::same_as<void>;

  /**
   * @brief Mutate the genome. This is called after selection to seed the next
   * generation of individuals.
   *
   * @param params Parameters
   * @param rng Random number generator
   */
  { genotype.mutate(params, rng) } -> std::same_as<void>;

  /**
   * @brief Callback to run when ancestry gets updated (i.e. when the population gets persisted).
   * This is useful for resetting states that are tracked in between persisted generations.
   */
  { genotype.ancestry_callback() } -> std::same_as<void>;
};

template <class G>
concept PrunableGenotype = requires(G g, rng::RNG &rng) {
  /**
   * @brief Randomly mutate the genotype in an attempt to remove (prune) unnecessary
   * elements from the genotype.
   *
   * @param rng Random number generator
   */
  { g.random_prune(rng) } -> std::same_as<void>;
};

template <class P, class G>
concept Phenotype = requires(
  P phenotype,
  G genotype,
  const Parameters &params,
  rng::RNG &rng
) {
  { phenotype.fitness } -> std::same_as<double&>;

  /**
   * @brief Function that will be called before the evolutionary loop starts.
   * Things such as caches can be initialized within this function.
   * If not applicable, do not override this function.
   *
   * @param params Parameters
   */
  { P::pre_run(params) } -> std::same_as<void>;

  /**
   * @brief Initialize a new phenotype.
   *
   * @param params Parameters
   */
  { phenotype.init(params) } -> std::same_as<void>;

  /**
   * @brief Map the genotype to its phenotype. This is called during evaluation
   * before determining the fitness.
   *
   * @param genotype Genotype of an individual
   * @param params Parameters
   * @param rng Randon number generator
   */
  { phenotype.from_genotype(genotype, params, rng) } -> std::same_as<void>;

  /**
   * @brief Calculate the fitness of an individual based on its phenotype.
   *
   * @param params Parameters
   */
  { phenotype.determine_fitness(params) } -> std::same_as<void>;
};

template<class G, class P>
concept GPM = EvolvableGenotype<G> && Phenotype<P, G>;
} // namespace grn

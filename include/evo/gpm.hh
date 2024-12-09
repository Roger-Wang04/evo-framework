#pragma once

#include <thirdparty/json.hpp>

#include "evo/parameters.hh"
#include "evo/rng.hh"

using json = nlohmann::json;

namespace gpm {
/**
 * @brief An evolvable genotype describes the structure of the evolvable
 * elements and how they are mutated throughout evolution.
 *
 * @tparam G Genotype
 */
template <class G>
concept EvolvableGenotype =
    requires(G genotype, const Parameters &params, rng::RNG &rng) {
      /**
       * @brief Create a random genome. This is called at the start to
       * initialize the population.
       *
       * @param params Parameters
       * @param rng Random number generator
       */
      { genotype.init_random(params, rng) } -> std::same_as<void>;

      /**
       * @brief Mutate the genome. This is called after selection to seed the
       * next generation of individuals.
       *
       * @param params Parameters
       * @param rng Random number generator
       */
      { genotype.mutate(params, rng) } -> std::same_as<void>;

      /**
       * @brief Callback to run when ancestry gets updated (i.e. when the
       * population gets persisted). This is useful for resetting states that
       * are tracked in between persisted generations. If not needed, implement
       * as an empty function.
       */
      { genotype.ancestry_callback() } -> std::same_as<void>;
    };

/**
 * @brief A phenotype is linked to a genotype, and it describes how the
 * associated genotype maps to the provided phenotype.
 *
 * @tparam P Phenotype
 * @tparam G Genotype
 */
template <class P, class G>
concept BasePhenotype = requires(P phenotype, const G &genotype,
                                 const Parameters &params, rng::RNG &rng) {
  /**
   * @brief Function that will be called before the evolutionary loop
   * starts. Things such as caches can be initialized within this function.
   * If not applicable, implement as empty function.
   *
   * @param params Parameters
   */
  { P::pre_run(params) } -> std::same_as<void>;

  /**
   * @brief Function that will be called before the evolutionary loop
   * starts in each thread.
   * If not applicable, implement as empty function.
   *
   * @param params Parameters
   */
  { P::pre_run_thread(params) } -> std::same_as<void>;

  /**
   * @brief The constructor of the phenotype class should map the genotype to
   * its phenotype. This is called during evaluation before determining the
   * fitness.
   *
   * @param genotype Genotype of an individual
   * @param params Parameters
   * @param rng Random number generator
   */
  P(genotype, params, rng);

  /**
   * @brief Calculate the fitness of an individual based on its phenotype.
   * This method should set the value of the `fitness` instance variable.
   *
   * @param params Parameters
   * @param rng Random number generator
   */
  { phenotype.determine_fitness(params, rng) } -> std::same_as<void>;

  /**
   * @brief JSON data that will be persisted for only the best agent of the
   * generation for each save point. This is useful for being able to
   * quickly inspect the fittest individual from a generation, while
   * avoiding storing the whole (potentially large) phenotype for every
   * agent, which could use a lot of storage space.
   *
   * @param params Parameters
   */
  { phenotype.json_verbose() } -> std::same_as<json>;
};


/**
 * @brief Single objective phenotype with single fitness criterion.
 *
 * @tparam P Phenotype
 * @tparam G Genotype
 */
template <class P, class G>
concept SingleObjectivePhenotype = BasePhenotype<P, G> && requires(P phenotype) {
  { phenotype.fitness } -> std::same_as<double &>;
};

/**
 * @brief Multi objective phenotype for multiple fitness criteria.
 *
 * @tparam P Phenotype
 * @tparam G Genotype
 */
template <class P, class G>
concept MultiObjectivePhenotype = BasePhenotype<P, G> && requires(P phenotype) {
  { P::N_OBJECTIVES } -> std::same_as<const std::size_t &>;
  { phenotype.fitness } -> std::same_as<std::array<double, P::N_OBJECTIVES> &>;
};

/**
 * @brief Calculate the average fitness for a multi objective phenotype. Or, in
 * other words, linearly scalarise the objective fitnesses with equal weights.
 *
 * @tparam P MultiObjectivePhenotype
 * @tparam G Genotype
 * @param phenotype Phenotype
 * @return Average fitness for all objectives
 */
template <class P, class G>
  requires MultiObjectivePhenotype<P, G>
inline double avg_multiobjective_fitness(const P &phenotype) {
  double fitness_sum = std::accumulate(phenotype.fitness.cbegin(),
                                       phenotype.fitness.cend(), 0.0);
  return fitness_sum / (double)phenotype.N_OBJECTIVES;
}

/**
 * @brief A phenotype is either a single or multi objective phenotype.
 *
 * @tparam P Phenotype
 * @tparam G Genotype
 */
template <class P, class G>
concept Phenotype = SingleObjectivePhenotype<P, G> || MultiObjectivePhenotype<P, G>;

/**
 * @brief A genotype-phenotype map should implement the `EvolvableGenotype`
 * concept on the Genotype type, as well as implementing the `Phenotype` concept
 * on the Phenotype and Genotype types.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 */
template <class G, class P>
concept GPM = EvolvableGenotype<G> && Phenotype<P, G>;

/**
 * @brief A prunable genotype is one that defines a prune operator, as well as
 * the ability to apply and undo a prune operation. As a result, the genotype
 * can be iteratively pruned to its minimum functional state by traversing the
 * prune graph as defined by the prune operator.
 *
 * @tparam G Genotype
 */
template <class G>
concept PrunableGenotype =
    requires(G genotype, const typename G::Prune &prune) {
      /**
       * @brief A prune usually describes a mutation that would reduce the
       * genotype's size.
       */
      typename G::Prune;

      { genotype.length } -> std::same_as<std::size_t &>;

      /**
       * @brief Get all possible prunes.
       *
       * @return List of all prunes possible on the current genotype
       */
      {
        genotype.get_all_prunes()
      } -> std::same_as<std::vector<typename G::Prune>>;

      /**
       * @brief Apply a prune.
       *
       * @param mutation Prune to apply
       */
      { genotype.apply_prune(prune) } -> std::same_as<void>;

      /**
       * @brief Undo a prune.
       *
       * @param mutation Prune to undo
       */
      { genotype.undo_prune(prune) } -> std::same_as<void>;
    };
}  // namespace gpm

#include "evo/gpm.hh"

/**
 * @brief NoopPhenotype is a phenotype that does nothing. Useful for
 * investigating genome evolution in the absence of phenotypes and selection.
 *
 * @tparam G Genotype
 */
template <class G>
  requires gpm::EvolvableGenotype<G>
class NoopPhenotype {
 public:
  NoopPhenotype() {}

  NoopPhenotype(const G &, const Parameters &, rng::RNG &) {}
  static void pre_run(const Parameters &) {}
  static void pre_run_thread(const Parameters &) {}
  void determine_fitness(const Parameters &, rng::RNG &) {}
  json json_verbose() const { return json{}; }

  double fitness{1};
};

// Serialization functions
template <class G>
  requires gpm::EvolvableGenotype<G>
void to_json(json &, const NoopPhenotype<G> &) {}

template <class G>
  requires gpm::EvolvableGenotype<G>
void from_json(const json &, NoopPhenotype<G> &) {}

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

  static void pre_run(const Parameters &) {}
  void from_genotype(const G &, const Parameters &, rng::RNG &) {}
  void determine_fitness(const Parameters &) {}
  json json_verbose() const { return json{}; }

  double fitness{1};
};

// Serialization functions
template <class G>
  requires gpm::EvolvableGenotype<G>
void to_json(json &j, const NoopPhenotype<G> &phenotype) {
  j = json{ {"fitness", phenotype.fitness} };
}

template <class G>
  requires gpm::EvolvableGenotype<G>
void from_json(const json &j, NoopPhenotype<G> &phenotype) {
  j.at("fitness").get_to(phenotype.fitness);
}

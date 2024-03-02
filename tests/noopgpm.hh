#include "evo/gpm.hh"

class NoopGenotype {
public:
  NoopGenotype() {}

  void mutate(const Parameters &, rng::RNG &) {}
  void init_random(const Parameters &, rng::RNG &) {}
  void ancestry_callback() {}
};

class NoopPhenotype {
public:
  typedef NoopGenotype Genotype;

  NoopPhenotype() {}

  static void pre_run(const Parameters &) {}
  void init(const Parameters &) {}
  void from_genotype(const Genotype &, const Parameters &, rng::RNG &) {}
  void determine_fitness(const Parameters &) {}
  json json_verbose() { return json{}; }

  double fitness;
};

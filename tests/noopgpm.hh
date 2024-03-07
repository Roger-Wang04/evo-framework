#include "evo/gpm.hh"
#include "evo/phenotypes/noop.hh"

class NoopGenotype {
public:
  NoopGenotype() {}

  void mutate(const Parameters &, rng::RNG &) {}
  void init_random(const Parameters &, rng::RNG &) {}
  void ancestry_callback() {}
};

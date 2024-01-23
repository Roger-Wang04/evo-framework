#include <iostream>
#include "linear_genome.hpp"
#include "rng.hpp"

int main (int argc, char *argv[]) {
  Parameters params;
  auto rng = rng::init_seeded_rng(11);
  LinearGenome genome = LinearGenome::new_random(params, rng);

  std::cout << genome << '\n';

  return 0;
}

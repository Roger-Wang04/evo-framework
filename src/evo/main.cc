#include <iostream>
#include "linear_genome.hh"
#include "rng.hh"

using Genotype = LinearGenome;

int main (int argc, char *argv[]) {
  Parameters params;
  auto rng = rng::init_seeded_rng(11);

  Genotype genome;
  genome.init_random(params, rng);

  std::cout << genome << '\n';

  return 0;
}

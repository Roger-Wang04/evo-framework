#pragma once

#include "analyse-bin/cli.hh"

const std::size_t DEFAULT_MUTATION_SAMPLES = 500;
const bool DEFAULT_FIXED_MORPHOLOGY = false;

class MutationNeighbourhoodCLI : public BaseCLIArgs {
 public:
  std::size_t mutation_samples{DEFAULT_MUTATION_SAMPLES};
  bool fixed_morphology = DEFAULT_FIXED_MORPHOLOGY;

  MutationNeighbourhoodCLI(int argc, char *argv[]);

  friend std::ostream &operator<<(std::ostream &out,
                                  const MutationNeighbourhoodCLI &cli_args);
};

void mutation_neighbourhood_analysis(int argc, char *argv[]);

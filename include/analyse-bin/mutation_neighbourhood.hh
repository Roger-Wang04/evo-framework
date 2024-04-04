#pragma once

#include "analyse-bin/cli.hh"

class MutationNeighbourhoodCLI : public BaseCLIArgs {
 public:
  MutationNeighbourhoodCLI(int argc, char *argv[]);

  friend std::ostream &operator<<(std::ostream &out,
                                  const MutationNeighbourhoodCLI &cli_args);
};

void mutation_neighbourhood_analysis(int argc, char *argv[]);

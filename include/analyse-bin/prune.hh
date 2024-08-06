#pragma once

#include "analyse-bin/cli.hh"

#include <cstddef>

const double DEFAULT_FITNESS_FRAC = 0.95;

class PruneCLIArgs : public BaseCLIArgs {
 public:
  double fitness_frac{DEFAULT_FITNESS_FRAC};
  bool rand_prune{false};
  std::optional<std::size_t> n_sample_morphologies;

  PruneCLIArgs(int argc, char *argv[]);

  friend std::ostream &operator<<(std::ostream &out,
                                  const PruneCLIArgs &cli_args);
};

void prune_analysis(int argc, char *argv[]);

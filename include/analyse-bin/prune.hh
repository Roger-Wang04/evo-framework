#pragma once

#include "analyse-bin/cli.hh"

#include <cstddef>

const std::size_t DEFAULT_PRUNE_ITERS = 500;

class PruneCLIArgs : public BaseCLIArgs {
 public:
  std::size_t n_prune_iters{DEFAULT_PRUNE_ITERS};

  PruneCLIArgs(int argc, char *argv[]);

  friend std::ostream &operator<<(std::ostream &out,
                                  const PruneCLIArgs &cli_args);
};

void prune_analysis(int argc, char *argv[]);
void print_help_prune(const char *program_name);

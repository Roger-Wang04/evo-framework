#pragma once

#include "analyse-bin/cli.hh"

const std::size_t DEFAULT_SAMPLE_FREQUENCY = 5;

class DevelopCLIArgs : public BaseCLIArgs {
 public:
  std::optional<std::size_t> dev_time;
  std::size_t sample_frequency{DEFAULT_SAMPLE_FREQUENCY};

  DevelopCLIArgs(int argc, char *argv[]);

  friend std::ostream &operator<<(std::ostream &out,
                                  const DevelopCLIArgs &cli_args);
};

void develop_analysis(int argc, char *argv[]);
void print_help_develop(const char *program_name);

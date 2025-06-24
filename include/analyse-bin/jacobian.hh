#pragma once

#include "analyse-bin/cli.hh"
#include "analyse-bin/develop.hh"  // DEFAULT_SAMPLE_FREQUENCY

class JacobianCLIArgs : public BaseCLIArgs {
 public:
  std::optional<std::size_t> dev_time;
  std::optional<std::string> output_file;
  std::size_t sample_frequency{DEFAULT_SAMPLE_FREQUENCY};
  std::optional<std::size_t> morphology_id;
  bool sensitivity_jac{false};
  bool normalised_jac{false};
  std::optional<std::string> agent_file;

  JacobianCLIArgs(int argc, char *argv[]);

  const std::string get_morphology_id_filename_suffix() const;
  const std::string get_sensitivity_jac_filename_suffix() const;
  friend std::ostream &operator<<(std::ostream &out,
                                  const JacobianCLIArgs &cli_args);
};

void jacobian_analysis(int argc, char *argv[]);

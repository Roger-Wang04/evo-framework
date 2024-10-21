#pragma once

#include "analyse-bin/cli.hh"
#include <unordered_set>

const std::size_t DEFAULT_SAMPLE_FREQUENCY = 5;

class DevelopCLIArgs : public BaseCLIArgs {
 public:
  std::optional<std::size_t> dev_time;
  std::optional<std::string> output_file;
  std::size_t sample_frequency{DEFAULT_SAMPLE_FREQUENCY};
  std::optional<std::size_t> morphology_id;
  bool save_mrna_states{false};
  bool all_morphologies{false};
  bool all_morphologies_protein_states{false};
  std::optional<std::string> agent_file;
  std::optional<std::unordered_set<std::size_t>> knockout_gene_types;
  std::optional<std::unordered_set<std::size_t>> knockout_gene_idxs;
  std::optional<std::size_t> overexpress_gene_type;
  std::optional<double> overexpress_gene_conc;

  DevelopCLIArgs(int argc, char *argv[]);

  const std::string get_morphology_id_filename_suffix() const;
  const std::string get_knockout_filename_suffix() const;
  const std::string get_overexpress_filename_suffix() const;
  friend std::ostream &operator<<(std::ostream &out,
                                  const DevelopCLIArgs &cli_args);
private:
  std::unordered_set<std::size_t> parse_knockout_gene_types(
      const std::string &optarg) const;
};

void develop_analysis(int argc, char *argv[]);

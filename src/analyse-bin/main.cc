#include <filesystem>
#include <iostream>

#include "analyse-bin/agent_analysis.hh"
#include "analyse-bin/cli.hh"
#include "evo-bin/simulation.hh"

#include "analyse-bin/prune.hh"
#include "analyse-bin/develop.hh"
#include "analyse-bin/mutation_neighbourhood.hh"

/**
 * @brief Table used to map analysis type string passed from command line to
 * analysis type enum.
 */
const std::map<std::string, AnalysisType> analysis_type_map = {
  {"develop", AnalysisType::Develop},
  {"prune", AnalysisType::Prune},
  {"delete_gene", AnalysisType::DeleteGene},
  {"mutation_neighbourhood", AnalysisType::MutationNeighbourhood},
};

std::optional<AnalysisType> get_analysis_type(std::string analysis_type_str);
void print_general_help(const char *program_name);
Parameters load_parameters(const Serializer &serializer,
                           const std::optional<std::string> &parameter_file);

int main(int argc, char *argv[]) {
  if (argc < 2) {
    print_general_help(argv[0]);
  }

  const std::optional<AnalysisType> analysis_type = get_analysis_type(argv[1]);

  if (!analysis_type) {
    std::cerr << "Invalid analysis type '" << argv[1]
              << "', available analyses are: ";
    for (const auto &[analysis_name, _] : analysis_type_map) {
      std::cerr << analysis_name << " ";
    }
    std::cerr << "\n";
    exit(-1);
  }

  init_logging(argc, argv);

  switch (*analysis_type) {
    case AnalysisType::Develop:
      develop_analysis(argc, argv);
      break;
    case AnalysisType::Prune:
      prune_analysis(argc, argv);
      break;
    case AnalysisType::DeleteGene:
      // delete_gene_analysis(argc, argv);
      break;
    case AnalysisType::MutationNeighbourhood:
      mutation_neighbourhood_analysis(argc, argv);
      break;
  }

  return 0;
}

std::optional<AnalysisType> get_analysis_type(std::string analysis_type_str) {
  const auto analysis_type_iter = analysis_type_map.find(analysis_type_str);

  if (analysis_type_iter == analysis_type_map.end()) {
    return {};
  } else {
    return analysis_type_iter->second;
  }
}

void print_general_help(const char *program_name) {
  std::cerr << "Usage: " << program_name << " [ANALYSIS_TYPE] [OPTIONS]"
            << "\n"
               "\n"
               "Available analysis types: ";

  for (const auto &[analysis_name, _] : analysis_type_map) {
    std::cerr << analysis_name << " ";
  }

  std::cerr << "\n\n"
               "For analysis specific options, see "
            << program_name << " [ANALYSIS_TYPE] --help\n";

  exit(1);
}

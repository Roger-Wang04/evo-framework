#include "evo/phenotypes/petal/petal.hh"
#include "evo-bin/simulation.hh"
#include "analyse-bin/cli.hh"
#include "analyse-bin/agent_analysis.hh"

#include <filesystem>
#include <iostream>

// Genotype and phenotype to use
using Genotype = LinearGenome;
using Phenotype = PetalPhenotype;

/**
 * @brief Table used to map analysis type string passed from command line to
 * analysis type enum.
 */
const std::map<std::string, AnalysisType> analysis_type_map = {
  {"develop", AnalysisType::Develop},
  {"prune", AnalysisType::Prune},
  {"delete_gene", AnalysisType::DeleteGene},
};

std::optional<AnalysisType> get_analysis_type(std::string analysis_type_str);
void print_general_help(const char *program_name);
Parameters load_parameters(
  const Serializer &serializer,
  const std::optional<std::string> &parameter_file
);

// Analysis functions
void develop_analysis(int argc, char *argv[]);
void prune_analysis(int argc, char *argv[]);
void delete_gene_analysis(int argc, char *argv[]);

int main(int argc, char *argv[]) {
  if (argc < 2) {
    print_general_help(argv[0]);
  }

  const std::optional<AnalysisType> analysis_type = get_analysis_type(argv[1]);

  if (!analysis_type) {
    std::cerr << "Invalid analysis type '" << argv[1] << "', available analyses are: ";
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
      delete_gene_analysis(argc, argv);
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
  std::cerr << "Usage: " << program_name << " [ANALYSIS_TYPE] [OPTIONS]" << "\n"
    "\n"
    "Available analysis types: ";

  for (const auto &[analysis_name, _] : analysis_type_map) {
    std::cerr << analysis_name << " ";
  }

  std::cerr << "\n\n"
    "For analysis specific options, see " << program_name << " [ANALYSIS_TYPE] --help\n";

  exit(1);
}

void develop_analysis(int argc, char *argv[]) {
  DevelopCLIArgs cli_args(argc, argv);
  int ok = cli_args.check_required_base_args();
  if (ok == -1) {
    std::cout << '\n';
    print_help_develop(argv[0]);
    exit(-1);
  }

  std::cout << "Develop analysis args:\n";
  std::cout << "----------------------------------\n";
  std::cout << cli_args;
  std::cout << "----------------------------------\n";

  Serializer run_dir_serializer = Serializer(*cli_args.run_dir);

  const auto [gen, agent] = find_agent_or_exit<Genotype, Phenotype>(
    run_dir_serializer,
    *cli_args.agent_id,
    cli_args.generation
  );

  LOG_S(INFO) << "Found agent " << agent.id << " in generation " << gen;

  Parameters params = load_parameters(run_dir_serializer, cli_args.parameter_file);
}

void prune_analysis(int argc, char *argv[]) {
  PruneCLIArgs cli_args(argc, argv);
  int ok = cli_args.check_required_base_args();
  if (ok == -1) {
    std::cout << '\n';
    print_help_prune(argv[0]);
    exit(-1);
  }

  std::cout << "Prune analysis args:\n";
  std::cout << "----------------------------------\n";
  std::cout << cli_args;
  std::cout << "----------------------------------\n";

  Serializer run_dir_serializer = Serializer(*cli_args.run_dir);

  const auto [gen, agent] = find_agent_or_exit<Genotype, Phenotype>(
    run_dir_serializer,
    *cli_args.agent_id,
    cli_args.generation
  );

  LOG_S(INFO) << "Found agent " << agent.id << " in generation " << gen;

  Parameters params = load_parameters(run_dir_serializer, cli_args.parameter_file);
}

void delete_gene_analysis(int argc, char *argv[]) {
}

Parameters load_parameters(
  const Serializer &serializer,
  const std::optional<std::string> &parameter_file
) {
  json params_json;

  if (parameter_file) {
    // Parse parameter file if given as CLI argument. This takes priority over
    // the parameters loaded when recovering a run
    LOG_S(INFO) << "Using custom parameters file " << *parameter_file;
    params_json = serializer.load_json(*parameter_file);
  } else {
    // Load parameters from run dir
    LOG_S(INFO) << "Loading parameters from run dir " << serializer.output_dir;
    params_json = serializer.load_json(serializer.output_dir / "parameters.json");
  }

  return params_json.template get<Parameters>();
}

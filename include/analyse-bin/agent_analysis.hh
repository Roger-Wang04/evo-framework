#pragma once

#include <filesystem>
#include <regex>

#include "analyse-bin/cli.hh"
#include "evo/agent.hh"
#include "evo/gpm.hh"
#include "evo/population.hh"

namespace fs = std::filesystem;

/**
 * @brief Find an agent in a given generation of a given run.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param run_dir Directory of run results
 * @param agent_id Id of the agent to find
 * @param generation Generation to find the agent in
 * @return Agent with agent_id from the given generation
 */
template <class G, class P>
  requires gpm::GPM<G, P>
std::optional<Agent<G, P>> find_agent_in_generation(Serializer run_dir_serializer,
                                                    std::int64_t agent_id,
                                                    std::size_t generation) {
  std::string pop_file_name = "population_" + std::to_string(generation) + ".cbor";
  json population_json =
      Serializer::load_cbor(run_dir_serializer.output_dir / pop_file_name);

  Population<G, P> population;
  from_json(population_json, population);

  auto agent = std::find_if(
      population.agents.begin(), population.agents.end(),
      [&agent_id](const Agent<G, P> &agent) { return agent.id == agent_id; });

  if (agent != population.agents.end()) {
    return *agent;
  } else {
    return {};
  }
}

/**
 * @brief Search for an agent in a given run without knowing its generation.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param run_dir Directory of run results
 * @param agent_id Id of the agent to find
 * @return Agent with agent_id and the generation of the agent
 */
template <class G, class P>
  requires gpm::GPM<G, P>
std::optional<std::tuple<std::size_t, Agent<G, P>>> search_agent(
    fs::path run_dir, std::size_t agent_id) {
  std::vector<std::size_t> generations;

  std::regex re("population_([0-9]+).cbor");
  std::smatch m;

  for (const auto &dir_entry : fs::directory_iterator{run_dir}) {
    std::string filename = dir_entry.path().filename();
    if (std::regex_search(filename, m, re)) {
      std::size_t gen = stoi(m[1]);
      generations.push_back(gen);
    }
  }

  std::sort(generations.begin(), generations.end(), std::greater<>());

  for (const auto &gen : generations) {
    if (auto agent = find_agent_in_generation<G, P>(run_dir, agent_id, gen)) {
      return std::make_tuple(gen, *agent);
    }
  }

  return {};
}

/**
 * @brief Find an agent in a given generation if the generation is given,
 * otherwise search for the agent in all generations.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param run_dir Directory of run results
 * @param agent_id Id of the agent to find
 * @param generation Optional generation of the agent
 * @return Agent with agent_id and the generation of the agent
 */
template <class G, class P>
  requires gpm::GPM<G, P>
std::optional<std::tuple<std::size_t, Agent<G, P>>> find_agent(
    Serializer run_dir_serializer, std::int64_t agent_id,
    std::optional<std::size_t> generation) {
  if (!generation) {
    // Generation is not given, we need to do extra work by searching every
    // population file for the agent
    return search_agent<G, P>(run_dir_serializer.output_dir, agent_id);
  } else {
    // If the generation of the agent is given, simply load the agent from that
    // generation's population file
    auto agent =
        find_agent_in_generation<G, P>(run_dir_serializer, agent_id, *generation);

    if (agent) {
      return std::make_tuple(*generation, *agent);
    } else {
      return {};
    }
  }
}

template <class G, class P>
  requires gpm::GPM<G, P>
std::tuple<std::size_t, Agent<G, P>> find_agent_or_exit(
    Serializer run_dir_serializer, std::int64_t agent_id,
    std::optional<std::size_t> generation) {
  auto agent_result = find_agent<G, P>(run_dir_serializer, agent_id, generation);

  if (!agent_result) {
    if (generation) {
      std::cerr << "Could not find agent " << agent_id << " in generation "
                << *generation
                << ". Maybe you passed the wrong generation? Try re-running "
                   "without the explicit -g flag.\n";
    } else {
      std::cerr << "Agent with id " << agent_id << " does not occur in "
                << run_dir_serializer.output_dir << "\n";
    }

    exit(-1);
  }

  return *agent_result;
}

inline Parameters load_parameters(const Serializer &serializer,
                                  const BaseCLIArgs &cli_args) {
  json params_json;

  if (cli_args.parameter_file) {
    // Parse parameter file if given as CLI argument. This takes priority over
    // the parameters loaded when recovering a run
    LOG_S(INFO) << "Using custom parameters file " << *cli_args.parameter_file;
    params_json = Serializer::load_json(*cli_args.parameter_file);
  } else {
    // Load parameters from run dir
    LOG_S(INFO) << "Loading parameters from run dir " << serializer.output_dir;
    params_json = Serializer::load_json(serializer.output_dir / "parameters.json");
  }

  Parameters params = params_json.template get<Parameters>();

  // Overwrite certain keys by JSON merge patch if given
  if (cli_args.overwrite_parameters_json) {
    params = json_patch_parameters(params, *cli_args.overwrite_parameters_json);
  }

  return params;
}

template <class G, class P>
  requires gpm::GPM<G, P>
inline Agent<G, P> load_agent(const Serializer &serializer,
                              const BaseCLIArgs &cli_args) {
  if (auto agent_file = cli_args.agent_file) {
    // Direct path to a JSON file with agent passed
    json agent_json = Serializer::load_json(*agent_file);
    auto agent = agent_json.template get<Agent<G, P>>();

    LOG_S(INFO) << "Loaded agent " << agent.id << " from " << *agent_file;

    return agent;
  } else {
    // Find agent in results directory
    auto [gen, agent] = find_agent_or_exit<G, P>(serializer, *cli_args.agent_id,
                                                 cli_args.generation);

    LOG_S(INFO) << "Found agent " << agent.id << " in generation " << gen;

    return agent;
  }
}

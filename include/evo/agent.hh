#pragma once

#include <thirdparty/json.hpp>

#include "evo/genotypes/linear_genome.hh"
#include "evo/gpm.hh"
#include "evo/phenotypes/cell_1d.hh"

using json = nlohmann::json;

template <class G, class P>
  requires gpm::GPM<G, P>
class Agent {
 public:
  std::int64_t id;
  std::int64_t parent_id{-1};
  std::int64_t ancestor{-1};

  G genotype{};
  P phenotype{};

  Agent() = default;

  /**
   * @brief Create an agent with a random genotype.
   *
   * @param id Agent id
   * @param params Parameters
   * @param rng Random number generator
   */
  Agent(std::int64_t id, const Parameters &params, rng::RNG &rng) : id(id) {
    this->genotype.init_random(params, rng);
  }

  /**
   * @brief Create an agent from a parent, copying over the parent's genotype.
   *
   * @param id Agent id
   * @param params Parameters
   * @param parent Parent agent
   */
  Agent(std::int64_t id, const Agent<G, P> &parent)
    : id(id),
      parent_id(parent.id),
      ancestor(parent.ancestor),
      genotype(parent.genotype) {}
};

// Serialization functions
template <class G, class P>
  requires gpm::GPM<G, P>
void to_json(json &j, const Agent<G, P> &agent) {
  j = json{
    {"id", agent.id},
    {"parent_id", agent.parent_id},
    {"ancestor", agent.ancestor},
    {"genotype", agent.genotype},
    {"phenotype", agent.phenotype}
  };
}

template <class G, class P>
  requires gpm::GPM<G, P>
void from_json(const json &j, Agent<G, P> &agent) {
  j.at("id").get_to(agent.id);
  j.at("parent_id").get_to(agent.parent_id);
  j.at("ancestor").get_to(agent.ancestor);
  j.at("genotype").get_to(agent.genotype);
  j.at("phenotype").get_to(agent.phenotype);
}

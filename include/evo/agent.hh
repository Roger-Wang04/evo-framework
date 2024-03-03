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
  std::int64_t parent_id;
  std::int64_t ancestor;
  double fitness;

  G genotype;
  P phenotype;

  Agent() {}
  Agent(std::int64_t id, const Parameters &params, rng::RNG &rng);
  Agent(std::int64_t id, const Parameters &params, const Agent<G, P> &parent);
};

/**
 * @brief Create an agent with a random genotype.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param id Agent id
 * @param params Parameters
 * @param rng Random number generator
 */
template <class G, class P>
  requires gpm::GPM<G, P>
Agent<G, P>::Agent(std::int64_t id, const Parameters &params, rng::RNG &rng) {
  this->id = id;
  this->parent_id = -1;
  this->ancestor = -1;

  this->genotype.init_random(params, rng);

  this->phenotype.init(params);
}

/**
 * @brief Create an agent from a parent, copying over the parent's genotype.
 *
 * @tparam G Genotype
 * @tparam P Phenotype
 * @param id Agent id
 * @param params Parameters
 * @param parent Parent agent
 */
template <class G, class P>
  requires gpm::GPM<G, P>
Agent<G, P>::Agent(std::int64_t id, const Parameters &params,
                   const Agent<G, P> &parent) {
  this->id = id;
  this->parent_id = parent.id;
  this->ancestor = parent.ancestor;
  this->genotype = parent.genotype;

  // Reset phenotype --- recalculated for new genotype in next generation
  this->phenotype.init(params);
}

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

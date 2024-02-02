#pragma once

#include "evo/gpm.hh"
#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/cell_1d.hh"

#include <thirdparty/json.hpp>

using json = nlohmann::json;

template<class G, class P>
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

  friend std::ostream& operator<<(std::ostream& out, const Agent &agent);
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
template<class G, class P>
requires gpm::GPM<G, P>
Agent<G, P>::Agent(std::int64_t id, const Parameters &params, rng::RNG &rng) {
  this->id = id;
  this->parent_id = -1;
  this->ancestor = -1;
  this->fitness = -1.0;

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
template<class G, class P>
requires gpm::GPM<G, P>
Agent<G, P>::Agent(std::int64_t id, const Parameters &params, const Agent<G, P> &parent) {
  this->id = id;
  this->parent_id = parent.id;
  this->ancestor = parent.ancestor;
  this->fitness = -1.0;
  this->genotype = parent.genotype;

  // Reset phenotype --- recalculated for new genotype in next generation
  this->phenotype.init(params);
}

// Serialization functions
template<class G, class P>
requires gpm::GPM<G, P>
void to_json(json &j, const Agent<G, P> &agent) {
  j = json{
    {"id", agent.id},
    {"parent_id", agent.parent_id},
    {"ancestor", agent.ancestor},
    {"fitness", agent.fitness},
    {"genotype", agent.genotype},
  };
}

template<class G, class P>
requires gpm::GPM<G, P>
void from_json(const json &j, Agent<G, P> &agent) {
  j.at("id").get_to(agent.id);
  j.at("parent_id").get_to(agent.parent_id);
  j.at("ancestor").get_to(agent.ancestor);
  j.at("fitness").get_to(agent.fitness);
  j.at("genotype").get_to(agent.genotype);
}

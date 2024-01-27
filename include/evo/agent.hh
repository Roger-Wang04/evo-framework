#pragma once

#include "evo/gpm.hh"

template<class G, class P> requires gpm::GPM<G, P>
class Agent {
public:
  std::size_t id;
  std::size_t parent_id;
  std::size_t ancestor;
  double fitness;

  G genotype;
  P phenotype;

  Agent(std::size_t id, const Parameters &params, rng::RNG &rng);
  Agent(std::size_t id, const Parameters &params, const Agent<G, P> &parent);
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
template<class G, class P> requires gpm::GPM<G, P>
Agent<G, P>::Agent(std::size_t id, const Parameters &params, rng::RNG &rng) {
  this->id = id;
  this->parent_id = -1;
  this->ancestor = -1;
  this->fitness = -1.0;

  this->genotype = G();
  this->genotype.init_random(params, rng);

  this->phenotype = P();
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
template<class G, class P> requires gpm::GPM<G, P>
Agent<G, P>::Agent(std::size_t id, const Parameters &params, const Agent<G, P> &parent) {
  this->id = id;
  this->parent_id = -1;
  this->ancestor = parent.ancestor;
  this->fitness = -1.0;
  this->genotype = parent.genotype;

  // Reset phenotype --- recalculated for new genotype in next generation
  this->phenotype = P();
  this->phenotype.init(params);
}

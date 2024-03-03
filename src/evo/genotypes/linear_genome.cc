#include "evo/genotypes/linear_genome.hh"

#include <algorithm>
#include <iostream>
#include <numeric>
#include <random>
#include <ranges>

TFBS::TFBS(std::size_t gene_id, double weight, const Parameters &params) {
  this->gene_id = gene_id;
  this->weight = weight;
  this->binding_affinity = params.init_binding_affinity;
  this->binding_affinity2 = this->binding_affinity * this->binding_affinity;
}

/**
 * @brief Generate a random TFBS weight.
 *
 * @param rng Random number generator
 * @return Random TFBS weight (-1.0 or 1.0)
 */
[[nodiscard]] double TFBS::random_weight(rng::RNG &rng) {
  if (rng::uniform(rng) < 0.5) {
    return 1.0;
  } else {
    return -1.0;
  }
}

Gene::Gene(std::size_t id, const Parameters &params) {
  this->id = id;
  this->max_expr = params.init_max_expr;
  this->decay_rate = params.init_decay_rate;
  this->tfbss.reserve(Gene::TFBS_RESERVE_SIZE);
}

LinearGenome::LinearGenome(std::vector<Gene> chromosome) {
  this->chromosome = chromosome;
  this->n_genes = this->chromosome.size();

  for (const auto &gene : this->chromosome) {
    this->n_tfbs += gene.tfbss.size();
  }
}

void LinearGenome::init_random(const Parameters &params, rng::RNG &rng) {
  this->length = 0;
  this->n_genes = 0;
  this->n_tfbs = 0;

  // Create list of all gene numbers in random order so that genes appear in
  // random order in the genome
  std::vector<std::size_t> gene_ids_order(params.n_gene_types);
  std::iota(gene_ids_order.begin(), gene_ids_order.end(), 0);
  std::shuffle(gene_ids_order.begin(), gene_ids_order.end(), rng);

  // Discrete uniform distribution used for sampling the gene type of TFBSs
  std::uniform_int_distribution<std::size_t> gene_dist(0,
                                                       params.n_gene_types - 1);

  // Discrete uniform distribution with mean n_avg_initial_tfbs with a = 1 gives
  // b = 2*n_avg_initial_tfbs - 1. Used for determining the random initial
  // number of TFBSs for a gene
  std::uniform_int_distribution<std::size_t> n_tfbs_dist(
      1, 2 * params.n_avg_initial_tfbs - 1);

  for (const auto &gene_id : gene_ids_order) {
    Gene new_gene(gene_id, params);

    const auto rand_n_tfbs = n_tfbs_dist(rng);

    // Create random TFBSs for the gene
    for (std::size_t i = 0; i < rand_n_tfbs; i++) {
      const std::size_t tfbs_gene_id = gene_dist(rng);
      const double tfbs_weight = TFBS::random_weight(rng);
      TFBS new_tfbs(tfbs_gene_id, tfbs_weight, params);
      new_gene.tfbss.push_back(new_tfbs);
      this->n_tfbs += 1;
      this->length += 1;
    }

    this->chromosome.push_back(new_gene);
    this->n_genes += 1;
    this->length += 1;
  }
}

void LinearGenome::mutate(const Parameters &params, rng::RNG &rng) {
  // Track which mutations occur in this generation
  std::vector<Mutation> mutation_tracker;
  mutation_tracker.reserve(this->length);

  // Whole genome duplication goes first such that the duplicated genome gets
  // mutated during this round of mutations
  const std::array<std::tuple<double, MutationType>, 1> wgd_mutation = {
    std::make_tuple(params.prob_whole_genome_duplication,
                    MutationType::WholeGenomeDuplication)
  };

  if (this->generate_mutation(wgd_mutation, rng)) {
    this->mutate_whole_genome_duplicate();
    // Whole genome duplication occurred, track
    mutation_tracker.push_back({MutationType::WholeGenomeDuplication, 0});
  }

  // Then we generate mutations for all genes and TFBSs
  const std::vector<GeneMutations> mutations =
      this->generate_genome_mutations(params, rng);
  this->track_genome_mutations(mutation_tracker, mutations);

  // Perform generated mutations
  this->apply_mutations(mutations, params, rng);

  // Finally, do the TFBS innovation mutation
  const std::array<std::tuple<double, MutationType>, 1> tfbs_innov_mutation = {
    std::make_tuple(params.prob_tfbs_innovation * this->length,
                    MutationType::TFBSInnovation)
  };

  if (this->generate_mutation(tfbs_innov_mutation, rng)) {
    auto tfbs_innovated_type = this->mutate_tfbs_innovate(params, rng);
    // TFBS innovation occurred, track its gene type
    mutation_tracker.push_back(
        {MutationType::TFBSInnovation, tfbs_innovated_type});
  }

  this->tracked_mutations.push_back(mutation_tracker);
}

void LinearGenome::ancestry_callback() { this->tracked_mutations.clear(); }

/**
 * @brief Generate the mutations which will occur on the genome. This
 * does not apply the mutations, it just populates the `mutations' struct which
 * will later be used to mutate the chromosome.
 *
 * @param params Parameters
 * @param rng Random number generator
 */
[[nodiscard]] std::vector<GeneMutations>
LinearGenome::generate_genome_mutations(const Parameters &params,
                                        rng::RNG &rng) const {
  std::vector<GeneMutations> mutations;
  mutations.reserve(this->n_genes);

  for (const auto &gene : this->chromosome) {
    GeneMutations gene_mutations(gene.tfbss.size());

    this->generate_mutate_gene_and_tfbs(gene, gene_mutations, params, rng);

    mutations.push_back(gene_mutations);
  }

  return mutations;
}

/**
 * @brief Generate the mutations which will occur on a gene and its TFBSs.
 *
 * @param gene Gene to generate mutations for (including its TFBSs)
 * @param mutations Mutations object to save mutations in
 * @param params Parameters
 * @param rng Random number generator
 */
void LinearGenome::generate_mutate_gene_and_tfbs(const Gene &gene,
                                                 GeneMutations &mutations,
                                                 const Parameters &params,
                                                 rng::RNG &rng) const {
  // First generate mutations for the TFBSs of the gene
  const std::array<std::tuple<double, MutationType>, 5> tfbs_mutations = {
    std::make_tuple(params.prob_tfbs_weight_rev,
                    MutationType::TFBSReverseWeight),
    std::make_tuple(params.prob_tfbs_duplication,
                    MutationType::TFBSDuplication),
    std::make_tuple(params.prob_tfbs_deletion, MutationType::TFBSDeletion),
    std::make_tuple(params.prob_tfbs_type_change,
                    MutationType::TFBSChangeType),
    std::make_tuple(params.prob_tfbs_binding_aff_change,
                    MutationType::TFBSChangeBindingAffinity)
  };

  for (std::size_t i = 0; i < gene.tfbss.size(); i++) {
    mutations.tfbs_mutations[i] = this->generate_mutation(tfbs_mutations, rng);
  }

  // Then generate a possible gene mutation
  const std::array<std::tuple<double, MutationType>, 4> gene_mutations = {
    std::make_tuple(params.prob_gene_duplication,
                    MutationType::GeneDuplication),
    std::make_tuple(params.prob_gene_deletion, MutationType::GeneDeletion),
    std::make_tuple(params.prob_gene_max_expr_change,
                    MutationType::GeneChangeMaxExpr),
    std::make_tuple(params.prob_gene_decay_change,
                    MutationType::GeneChangeDecayRate)
  };

  mutations.gene_mutation = this->generate_mutation(gene_mutations, rng);
}

/**
 * @brief Generate a potential mutation from a list of possible mutations and
 * their probability of occurring.
 *
 * @param mutations List of possible mutations
 * @param rng Random number generator
 * @return Optional mutation that occurs
 */
template <std::size_t N>
[[nodiscard]] std::optional<MutationType> LinearGenome::generate_mutation(
    const std::array<std::tuple<double, MutationType>, N> &mutations,
    rng::RNG &rng) const {
  const double r = rng::uniform(rng);
  double cum_prob = 0.0;

  for (const auto &[prob, mutation_type] : mutations) {
    if (r < cum_prob + prob) {
      // Said mutation occurs, save it and exit function
      return mutation_type;
    } else {
      cum_prob += prob;
    }
  }

  return {};
}

/**
 * @brief Apply the generated mutations on the chromosome.
 *
 * @param mutations Mutation object containing mutations to apply
 * @param params Parameters
 * @param rng Random number generator
 */
void LinearGenome::apply_mutations(const std::vector<GeneMutations> &mutations,
                                   const Parameters &params, rng::RNG &rng) {
  std::vector<std::size_t> deleted_genes;
  std::vector<Gene> duplicated_genes;

  deleted_genes.reserve(this->n_genes);
  duplicated_genes.reserve(this->n_genes);

  std::vector<std::size_t> deleted_tfbs;
  std::vector<TFBS> duplicated_tfbs;

  deleted_tfbs.reserve(Gene::TFBS_RESERVE_SIZE);
  duplicated_tfbs.reserve(Gene::TFBS_RESERVE_SIZE);

  for (std::size_t i = 0; i < mutations.size(); i++) {
    auto &gene = this->chromosome[i];
    const auto &gene_mutations = mutations[i];

    if (auto gene_mutation = gene_mutations.gene_mutation) {
      switch (*gene_mutation) {
        case MutationType::GeneDuplication:
          duplicated_genes.push_back(gene);
          break;
        case MutationType::GeneDeletion:
          deleted_genes.push_back(i);
          break;
        case MutationType::GeneChangeMaxExpr:
          this->mutate_gene_max_expr(gene, params, rng);
          break;
        case MutationType::GeneChangeDecayRate:
          this->mutate_gene_decay_rate(gene, params, rng);
          break;
        default:
          // TFBS mutations irrelevant for gene mutation field
          break;
      }
    }

    deleted_tfbs.clear();

    for (std::size_t j = 0; j < gene_mutations.tfbs_mutations.size(); j++) {
      if (auto tfbs_mutation = gene_mutations.tfbs_mutations[j]) {
        auto &tfbs = gene.tfbss[j];

        switch (*tfbs_mutation) {
          case MutationType::TFBSReverseWeight:
            this->mutate_tfbs_weight_rev(tfbs);
            break;
          case MutationType::TFBSDuplication:
            duplicated_tfbs.push_back(tfbs);
            break;
          case MutationType::TFBSDeletion:
            deleted_tfbs.push_back(j);
            break;
          case MutationType::TFBSChangeType:
            this->mutate_tfbs_type_change(tfbs, params, rng);
            break;
          case MutationType::TFBSChangeBindingAffinity:
            this->mutate_tfbs_binding_aff_change(tfbs, params, rng);
            break;
          default:
            // Gene mutations irrelevant for gene mutation field
            break;
        }
      }
    }

    // Need to be sorted in descending order for deleting
    std::sort(deleted_tfbs.begin(), deleted_tfbs.end(),
              [](const std::size_t &a, const std::size_t &b) { return a > b; });

    this->mutate_tfbs_delete(gene, deleted_tfbs);
  }

  std::sort(deleted_genes.begin(), deleted_genes.end(),
            [](const std::size_t &a, const std::size_t &b) { return a > b; });

  // We process deletions, duplicates, and TFBS innovations at the end as they
  // change the structue of the genome
  this->mutate_gene_delete(deleted_genes);

  this->mutate_gene_duplicate(duplicated_genes, rng);

  this->mutate_tfbs_duplicate(duplicated_tfbs, rng);

  // Do we want mutations to occur on newly duplicated TFBS/genes in the same
  // pass? In the current application this does not happen, but this
  // implementation grants full control of this, so if desired it could be
  // implemented.
}

void LinearGenome::mutate_gene_max_expr(Gene &gene, const Parameters &params,
                                        rng::RNG &rng) {
  std::normal_distribution<double> normal(0.0, params.std_gene_max_expr);
  double r = normal(rng);
  gene.max_expr += r;

  if (gene.max_expr > params.max_gene_max_expr) {
    gene.max_expr = params.max_gene_max_expr;
  } else if (gene.max_expr < params.min_gene_max_expr) {
    gene.max_expr = params.min_gene_max_expr;
  }
}

void LinearGenome::mutate_gene_decay_rate(Gene &gene, const Parameters &params,
                                          rng::RNG &rng) {
  std::normal_distribution<double> normal(0.0, params.std_gene_decay);
  double r = normal(rng);
  gene.decay_rate += r;

  if (gene.decay_rate > params.max_gene_decay) {
    gene.decay_rate = params.max_gene_decay;
  } else if (gene.decay_rate < params.min_gene_decay) {
    gene.decay_rate = params.min_gene_decay;
  }
}

void LinearGenome::mutate_tfbs_weight_rev(TFBS &tfbs) {
  tfbs.weight = -tfbs.weight;
}

void LinearGenome::mutate_tfbs_type_change(TFBS &tfbs, const Parameters &params,
                                           rng::RNG &rng) {
  std::uniform_int_distribution<std::size_t> gene_dist(0,
                                                       params.n_gene_types - 1);
  tfbs.gene_id = gene_dist(rng);
}

void LinearGenome::mutate_tfbs_binding_aff_change(TFBS &tfbs,
                                                  const Parameters &params,
                                                  rng::RNG &rng) {
  std::normal_distribution<double> normal(0.0, params.std_tfbs_binding_aff);
  double r = normal(rng);
  tfbs.binding_affinity += r;

  if (tfbs.binding_affinity > params.max_tfbs_binding_aff) {
    tfbs.binding_affinity = params.max_tfbs_binding_aff;
  } else if (tfbs.binding_affinity < params.min_tfbs_binding_aff) {
    tfbs.binding_affinity = params.min_tfbs_binding_aff;
  }

  tfbs.binding_affinity2 = tfbs.binding_affinity * tfbs.binding_affinity;
}

void LinearGenome::mutate_tfbs_delete(
    Gene &gene, const std::vector<std::size_t> &deleted_tfbs) {
  for (const auto &j : deleted_tfbs) {
    // Note that we can erase while iterating because we ensure that the indices
    // are sorted in descendent order such that the indices don't change when we
    // remove an item
    gene.tfbss.erase(gene.tfbss.begin() + j);

    this->n_tfbs -= 1;
    this->length -= 1;
  }
}

void LinearGenome::mutate_gene_delete(
    const std::vector<std::size_t> &deleted_genes) {
  for (const auto &i : deleted_genes) {
    std::size_t gene_n_tfbs = this->chromosome[i].tfbss.size();
    this->chromosome.erase(this->chromosome.begin() + i);

    this->n_genes -= 1;
    this->n_tfbs -= gene_n_tfbs;
    this->length -= 1 + gene_n_tfbs;
  }
}

void LinearGenome::mutate_tfbs_duplicate(std::vector<TFBS> &duplicated_tfbs,
                                         rng::RNG &rng) {
  std::uniform_int_distribution<std::size_t> gene_dist(
      0, this->chromosome.size() - 1);

  for (const auto &tfbs : duplicated_tfbs) {
    const auto rand_gene = gene_dist(rng);
    this->chromosome[rand_gene].tfbss.push_back(tfbs);

    this->n_tfbs += 1;
    this->length += 1;
  }
}

void LinearGenome::mutate_gene_duplicate(std::vector<Gene> &duplicated_genes,
                                         rng::RNG &rng) {
  for (const auto &gene : duplicated_genes) {
    std::uniform_int_distribution<std::size_t> chromosome_position_dist(
        0, this->chromosome.size());
    const std::size_t rand_position = chromosome_position_dist(rng);

    this->chromosome.insert(this->chromosome.begin() + rand_position, gene);

    const double gene_n_tfbs = gene.tfbss.size();

    this->n_genes += 1;
    this->n_tfbs += gene_n_tfbs;
    this->length += 1 + gene_n_tfbs;
  }
}

std::size_t LinearGenome::mutate_tfbs_innovate(const Parameters &params,
                                               rng::RNG &rng) {
  std::uniform_int_distribution<std::size_t> gene_dist(0,
                                                       params.n_gene_types - 1);
  std::uniform_int_distribution<std::size_t> genome_gene_dist(
      0, this->chromosome.size() - 1);

  const std::size_t tfbs_gene_id = gene_dist(rng);
  const double tfbs_weight = TFBS::random_weight(rng);

  TFBS new_tfbs(tfbs_gene_id, tfbs_weight, params);

  const std::size_t rand_gene = genome_gene_dist(rng);

  this->chromosome[rand_gene].tfbss.push_back(new_tfbs);

  this->length += 1;
  this->n_tfbs += 1;

  return tfbs_gene_id;
}

void LinearGenome::mutate_whole_genome_duplicate() {
  // Need to explicitely copy the genome in order to insert it properly behind
  // the original copy
  const auto chromosome_copy = this->chromosome;
  std::copy(chromosome_copy.begin(), chromosome_copy.end(),
            std::back_inserter(this->chromosome));

  this->n_genes *= 2;
  this->n_tfbs *= 2;
  this->length *= 2;
}

void LinearGenome::track_genome_mutations(
    std::vector<Mutation> &mutation_tracker,
    const std::vector<GeneMutations> &genome_mutations) const {
  for (std::size_t i = 0; i < genome_mutations.size(); i++) {
    const GeneMutations &gene_mutations = genome_mutations[i];
    const Gene &gene = this->chromosome[i];

    if (gene_mutations.gene_mutation) {
      // Gene mutation occurred, track which mutation and the type of the gene
      mutation_tracker.push_back({*gene_mutations.gene_mutation, gene.id});
    }

    for (std::size_t j = 0; j < gene_mutations.tfbs_mutations.size(); j++) {
      if (gene_mutations.tfbs_mutations[j]) {
        const TFBS &tfbs = gene.tfbss[j];
        // TFBS mutation occurred, track which mutation and the gene type of the
        // TFBS
        mutation_tracker.push_back(
            {*gene_mutations.tfbs_mutations[j], tfbs.gene_id});
      }
    }
  }
}

[[nodiscard]] std::vector<LinearGenome::Prune> LinearGenome::get_all_prunes()
    const {
  std::vector<Prune> prunes;
  prunes.reserve(this->n_genes + this->n_tfbs);

  // Note that order matters for traversing the prune tree: if we start with
  // "big effect" prunes (i.e. gene deletions), we might be able to eliminate
  // branches earlier as these type of prunes are more likely to have
  // catastrophic effect on fitness.
  for (std::size_t gene_i = 0; gene_i < this->chromosome.size(); gene_i++) {
    // So, first push the gene prunes.
    prunes.push_back(
        GenePrune{.gene_idx = gene_i, .gene = this->chromosome[gene_i]});
  }

  for (std::size_t gene_i = 0; gene_i < this->chromosome.size(); gene_i++) {
    // Then add the TFBS prunes are the end
    for (std::size_t tfbs_i = 0; tfbs_i < this->chromosome[gene_i].tfbss.size();
         tfbs_i++) {
      prunes.push_back(
          TFBSPrune{.gene_idx = gene_i,
                    .tfbs_idx = tfbs_i,
                    .tfbs = this->chromosome[gene_i].tfbss[tfbs_i]});
    }
  }

  return prunes;
}

void LinearGenome::apply_prune(const Prune &prune) {
  if (const auto gene_prune = std::get_if<GenePrune>(&prune)) {
    this->mutate_gene_delete({gene_prune->gene_idx});
  } else if (const auto tfbs_prune = std::get_if<TFBSPrune>(&prune)) {
    Gene &gene = this->chromosome[tfbs_prune->gene_idx];

    this->mutate_tfbs_delete(gene, {tfbs_prune->tfbs_idx});
  }
}

void LinearGenome::undo_prune(const Prune &prune) {
  if (const auto gene_prune = std::get_if<GenePrune>(&prune)) {
    // Put gene back in its place
    this->chromosome.insert(this->chromosome.begin() + gene_prune->gene_idx,
                            gene_prune->gene);

    const double gene_n_tfbs = gene_prune->gene.tfbss.size();

    this->n_genes += 1;
    this->n_tfbs += gene_n_tfbs;
    this->length += 1 + gene_n_tfbs;
  } else if (const auto tfbs_prune = std::get_if<TFBSPrune>(&prune)) {
    Gene &gene = this->chromosome[tfbs_prune->gene_idx];

    // Put TFBS back in its place
    gene.tfbss.insert(gene.tfbss.begin() + tfbs_prune->tfbs_idx,
                      tfbs_prune->tfbs);

    this->n_tfbs += 1;
    this->length += 1;
  }
}

// Functions for printing the linear genome
std::ostream &operator<<(std::ostream &out, const TFBS &tfbs) {
  out << "TFBS(" << tfbs.gene_id << ")";

  return out;
}

std::ostream &operator<<(std::ostream &out, const Gene &gene) {
  for (const auto &tfbs : gene.tfbss) {
    out << tfbs << " ";
  }

  out << "Gene(" << gene.id << ")";

  return out;
}

std::ostream &operator<<(std::ostream &out, const LinearGenome &genome) {
  out << "chromosome: ";

  for (const auto &gene : genome.chromosome) {
    out << gene << " ";
  }

  out << ", ";
  out << "n_genes: " << genome.n_genes;
  out << ", ";
  out << "n_tfbs: " << genome.n_tfbs;
  out << ", ";
  out << "length: " << genome.length;

  return out;
}

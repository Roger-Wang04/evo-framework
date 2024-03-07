#include <algorithm>
#include <iostream>
#include <numeric>
#include <random>
#include <ranges>

#include "evo/genotypes/linear_genome.hh"

// Uncomment this if you _DONT_ want to ensure that at least one copy of every
// single gene gets maintained in the genome throughout evolution. That is, when
// this is uncommented, your genome is NOT guaranteed to contain a copy of each
// gene at any time, and it may permanently lose genes.
// #define DO_NOT_KEEP_ONE_OF_EACH_GENE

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
  std::size_t max_tfbs = 2 * params.n_avg_initial_tfbs - 1;
  std::uniform_int_distribution<std::size_t> n_tfbs_dist(1, max_tfbs);

  for (const auto &gene_id : gene_ids_order) {
    Gene new_gene(gene_id, params);
    this->gene_id_counts[gene_id]++;

    const bool is_dimer = Gene::is_dimer(gene_id, params);

    if (!is_dimer) {
      // Generate random TFBSs for gene
      const auto rand_n_tfbs = n_tfbs_dist(rng);

      // Create random TFBSs for the gene if it's not a dimer
      for (std::size_t i = 0; i < rand_n_tfbs; i++) {
        const std::size_t tfbs_gene_id = gene_dist(rng);
        const double tfbs_weight = TFBS::random_weight(rng);
        new_gene.tfbss.emplace_back(tfbs_gene_id, tfbs_weight, params);

        this->n_tfbs++;
        this->length++;
      }
    }

    this->chromosome.push_back(std::move(new_gene));
    this->n_genes++;
    this->length++;
  }
}

void LinearGenome::mutate(const Parameters &params, rng::RNG &rng) {
  // Track which mutations occur in this generation
  std::vector<Mutation> mutation_tracker;
  mutation_tracker.reserve(this->length);

  // Whole genome duplication goes first such that the duplicated genome gets
  // mutated during this round of mutations
  const std::vector<std::tuple<double, MutationType>> wgd_mutation{
    std::make_tuple(params.prob_whole_genome_duplication,
                    MutationType::WholeGenomeDuplication)
  };

  if (this->generate_mutation(wgd_mutation, rng)) {
    this->mutate_whole_genome_duplicate(params);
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
  const std::vector<std::tuple<double, MutationType>> tfbs_innov_mutation{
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
  const std::vector<std::tuple<double, MutationType>> tfbs_mutations{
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
  std::vector<std::tuple<double, MutationType>> gene_mutations;

  if (Gene::is_dimer(gene.id, params)) {
    // Only two possible mutations for dimers: association and dissociation rate
    // changes
    gene_mutations = {
      std::make_tuple(params.prob_gene_dimer_association_change,
                      MutationType::GeneChangeDimerAssociationRate),
      std::make_tuple(params.prob_gene_dimer_dissociation_change,
                      MutationType::GeneChangeDimerDissociationRate)
    };
  } else {
    // Non-dimer genes can duplicate, delete, change their max expression, and
    // change their mRNA decay rate
    gene_mutations = {
      std::make_tuple(params.prob_gene_duplication,
                      MutationType::GeneDuplication),
      std::make_tuple(params.prob_gene_max_expr_change,
                      MutationType::GeneChangeMaxExpr),
      std::make_tuple(params.prob_gene_decay_change,
                      MutationType::GeneChangeDecayRate)
    };

    bool allow_gene_deletion = true;
#ifndef DO_NOT_KEEP_ONE_OF_EACH_GENE
    // If DO_NOT_KEEP_ONE_OF_EACH_GENE is not set, we need to check if the
    // gene to mutate is the only copy of that gene. If that is the case, we
    // can consider the gene deletion mutation, but otherwise not.
    //
    // If DO_NOT_KEEP_ONE_OF_EACH_GENE is set, this statement doesn't get
    // compiled and we will always allow gene deletions, regardless of
    // whether this gene is the last copy of its type.
    allow_gene_deletion = !this->is_only_copy(gene.id);
#endif

    if (allow_gene_deletion) {
      gene_mutations.push_back(
        std::make_tuple(params.prob_gene_deletion, MutationType::GeneDeletion)
      );
    }
  }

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
[[nodiscard]] std::optional<MutationType> LinearGenome::generate_mutation(
    const std::vector<std::tuple<double, MutationType>> &mutations,
    rng::RNG &rng) const {
  const double r = rng::uniform(rng);

  double cum_prob = 0.0;
  for (const auto &[prob, mutation_type] : mutations) {
    cum_prob += prob;
    if (r < cum_prob) {
      // Said mutation occurs, save it and exit function
      return mutation_type;
    }
  }

  // No mutation occurred
  return {};
}

/**
 * @brief Apply the generated mutations on the chromosome.
 *
 * @pandm mutations Mutation object containing mutations to apply
 * @param params Parameters
 * @param rng Random number generator
 */
void LinearGenome::apply_mutations(const std::vector<GeneMutations> &mutations,
                                   const Parameters &params, rng::RNG &rng) {
  std::vector<std::size_t> deleted_genes;
  std::vector<Gene> duplicated_genes;
  std::vector<std::size_t> deleted_tfbs;
  std::vector<TFBS> duplicated_tfbs;

  deleted_genes.reserve(this->n_genes);
  duplicated_genes.reserve(this->n_genes);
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
#ifdef USE_DIMERS
        case MutationType::GeneChangeDimerAssociationRate:
          this->mutate_gene_assoc_rate(gene, params, rng);
          break;
        case MutationType::GeneChangeDimerDissociationRate:
          this->mutate_gene_dissoc_rate(gene, params, rng);
          break;
#endif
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
    std::sort(deleted_tfbs.begin(), deleted_tfbs.end(), std::greater<>());

    this->mutate_tfbs_delete(gene, deleted_tfbs);
  }

  // Sort genes in descending order for deletion
  std::sort(deleted_genes.begin(), deleted_genes.end(), std::greater<>());

  // We process deletions, duplicates, and TFBS innovations at the end as they
  // change the structue of the genome
  this->mutate_gene_delete(deleted_genes);
  this->mutate_gene_duplicate(duplicated_genes, rng);

  if (!this->chromosome.empty()) {
    this->mutate_tfbs_duplicate(duplicated_tfbs, params, rng);
  }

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

#ifdef USE_DIMERS
void LinearGenome::mutate_gene_assoc_rate(Gene &gene, const Parameters &params,
                                          rng::RNG &rng) {
  std::normal_distribution<double> normal(0.0,
                                          params.std_gene_dimer_assoc_dissoc);
  double r = normal(rng);
  auto &[kon, _] = *gene.ks;
  kon += r;

  if (kon > params.max_gene_dimer_assoc_dissoc) {
    kon = params.max_gene_dimer_assoc_dissoc;
  } else if (kon < params.min_gene_dimer_assoc_dissoc) {
    kon = params.min_gene_dimer_assoc_dissoc;
  }
}

void LinearGenome::mutate_gene_dissoc_rate(Gene &gene, const Parameters &params,
                                           rng::RNG &rng) {
  std::normal_distribution<double> normal(0.0,
                                          params.std_gene_dimer_assoc_dissoc);
  double r = normal(rng);
  auto &[_, koff] = *gene.ks;
  koff += r;

  if (koff > params.max_gene_dimer_assoc_dissoc) {
    koff = params.max_gene_dimer_assoc_dissoc;
  } else if (koff < params.min_gene_dimer_assoc_dissoc) {
    koff = params.min_gene_dimer_assoc_dissoc;
  }
}
#endif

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

    this->n_tfbs--;
    this->length--;
  }
}

void LinearGenome::mutate_gene_delete(
    const std::vector<std::size_t> &deleted_genes) {
  for (const auto &i : deleted_genes) {
    const auto &gene = this->chromosome[i];
    this->gene_id_counts[gene.id]--;

    std::size_t gene_n_tfbs = gene.tfbss.size();
    this->chromosome.erase(this->chromosome.begin() + i);

    this->n_genes--;
    this->n_tfbs -= gene_n_tfbs;
    this->length -= 1 + gene_n_tfbs;
  }
}

void LinearGenome::mutate_tfbs_duplicate(std::vector<TFBS> &duplicated_tfbs,
                                         const Parameters &params,
                                         rng::RNG &rng) {
  std::uniform_int_distribution<std::size_t> gene_dist(
      0, this->chromosome.size() - 1);

  for (const auto &tfbs : duplicated_tfbs) {
    auto rand_gene_idx = gene_dist(rng);

    // Ensure we're not duplicating into a dimer gene, which can't have TFBSs
    while (Gene::is_dimer(this->chromosome[rand_gene_idx].id, params)) {
      rand_gene_idx = gene_dist(rng);
    }

    auto &rand_gene = this->chromosome[rand_gene_idx];

    rand_gene.tfbss.push_back(tfbs);

    this->n_tfbs++;
    this->length++;
  }
}

void LinearGenome::mutate_gene_duplicate(std::vector<Gene> &duplicated_genes,
                                         rng::RNG &rng) {
  for (const auto &gene : duplicated_genes) {
    std::uniform_int_distribution<std::size_t> chromosome_position_dist(
        0, this->chromosome.size());
    const std::size_t rand_position = chromosome_position_dist(rng);

    this->chromosome.insert(this->chromosome.begin() + rand_position, gene);

    this->gene_id_counts[gene.id]++;

    const double gene_n_tfbs = gene.tfbss.size();

    this->n_genes++;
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

  // Generate random gene id and weight of new TFBS
  const std::size_t tfbs_gene_id = gene_dist(rng);
  const double tfbs_weight = TFBS::random_weight(rng);

  TFBS new_tfbs(tfbs_gene_id, tfbs_weight, params);

  // Find random gene in the genome to insert the TFBS into
  std::size_t rand_gene_idx = genome_gene_dist(rng);

  // Ensure we're not innovating into a dimer gene, which can't have TFBSs
  while (Gene::is_dimer(this->chromosome[rand_gene_idx].id, params)) {
    rand_gene_idx = gene_dist(rng);
  }

  auto &rand_gene = this->chromosome[rand_gene_idx];

  // Insert it
  rand_gene.tfbss.push_back(new_tfbs);

  this->length++;
  this->n_tfbs++;

  return tfbs_gene_id;
}

void LinearGenome::mutate_whole_genome_duplicate(const Parameters &params) {
  // Need to explicitely copy the genome in order to insert it properly behind
  // the original copy
  std::vector<Gene> chromosome_copy = this->chromosome;

#ifdef USE_DIMERS
  // There should only be one copy of every dimer, so we need to assure that no
  // dimer genes are duplicated during whole genome duplications
  std::vector<std::size_t> dimer_gene_idxs;

  // Loop in reverse order such that the indices will be sorted in descending
  // order which means we can just delete them iteratively
  for (std::size_t i = chromosome_copy.size(); i-- > 0;) {
    const auto &gene = chromosome_copy[i];

    if (Gene::is_dimer(gene.id, params)) {
      dimer_gene_idxs.push_back(i);
    } else {
      // Only non-dimer genes gain a copy during whole genome duplication
      this->gene_id_counts[gene.id]++;
    }
  }

  // Delete dimer genes from copied chromosome so we keep one copy of the dimer
  // gene
  for (const auto i : dimer_gene_idxs) {
    chromosome_copy.erase(chromosome_copy.begin() + i);
  }

  std::copy(chromosome_copy.begin(), chromosome_copy.end(),
      std::back_inserter(this->chromosome));

  this->n_genes += chromosome_copy.size();
  this->n_tfbs *= 2;
  this->length = this->n_genes + this->n_tfbs;
#else
  std::copy(chromosome_copy.begin(), chromosome_copy.end(),
      std::back_inserter(this->chromosome));

  for (const auto &[gene_id, _] : this->gene_id_counts) {
    this->gene_id_counts[gene_id]++;
  }

  this->n_genes *= 2;
  this->n_tfbs *= 2;
  this->length *= 2;
#endif
}

[[nodiscard]] bool LinearGenome::is_only_copy(std::size_t gene_id) const {
  return this->gene_id_counts.at(gene_id) == 1;
}

void LinearGenome::track_genome_mutations(
    std::vector<Mutation> &mutation_tracker,
    const std::vector<GeneMutations> &genome_mutations) const {
  for (std::size_t i = 0; i < genome_mutations.size(); i++) {
    const GeneMutations &gene_mutations = genome_mutations[i];
    const Gene &gene = this->chromosome[i];

    if (gene_mutations.gene_mutation) {
      // Gene mutation occurred, track which mutation and the type of the gene
      mutation_tracker.emplace_back(*gene_mutations.gene_mutation, gene.id);
    }

    for (std::size_t j = 0; j < gene_mutations.tfbs_mutations.size(); j++) {
      if (gene_mutations.tfbs_mutations[j]) {
        const TFBS &tfbs = gene.tfbss[j];
        // TFBS mutation occurred, track which mutation and the gene type of the
        // TFBS
        mutation_tracker.emplace_back(
            *gene_mutations.tfbs_mutations[j], tfbs.gene_id);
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
      GenePrune{
        .gene_idx = gene_i,
        .gene = this->chromosome[gene_i],
      }
    );
  }

  for (std::size_t gene_i = 0; gene_i < this->chromosome.size(); gene_i++) {
    // Then add the TFBS prunes are the end
    for (std::size_t tfbs_i = 0; tfbs_i < this->chromosome[gene_i].tfbss.size();
         tfbs_i++) {
      prunes.push_back(
        TFBSPrune{
          .gene_idx = gene_i,
          .tfbs_idx = tfbs_i,
          .tfbs = this->chromosome[gene_i].tfbss[tfbs_i],
        }
      );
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

    this->n_genes++;
    this->n_tfbs += gene_n_tfbs;
    this->length += 1 + gene_n_tfbs;
  } else if (const auto tfbs_prune = std::get_if<TFBSPrune>(&prune)) {
    Gene &gene = this->chromosome[tfbs_prune->gene_idx];

    // Put TFBS back in its place
    gene.tfbss.insert(gene.tfbss.begin() + tfbs_prune->tfbs_idx,
                      tfbs_prune->tfbs);

    this->n_tfbs++;
    this->length++;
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

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <thirdparty/json.hpp>
#include <variant>
#include <vector>

#include "evo/gpm.hh"
#include "evo/parameters.hh"
#include "evo/rng.hh"

enum class MutationType {
  GeneDuplication,
  GeneDeletion,
  GeneChangeMaxExpr,
  GeneChangeDecayRate,
  GeneChangeDimerAssociationRate,
  GeneChangeDimerDissociationRate,

  TFBSReverseWeight,
  TFBSDuplication,
  TFBSDeletion,
  TFBSChangeType,
  TFBSChangeBindingAffinity,

  WholeGenomeDuplication,
  TFBSInnovation
};

/**
 * @class GeneMutations
 * @brief A container that holds the mutations that occur on a gene and its
 * correspondig TFBSs.
 */
class GeneMutations {
 public:
  std::optional<MutationType> gene_mutation;
  std::vector<std::optional<MutationType>> tfbs_mutations;

  GeneMutations(std::size_t n_tfbs)
    : gene_mutation(std::nullopt),
      tfbs_mutations(n_tfbs, std::nullopt) {}
};

struct TFBS {
  std::size_t gene_id;
  double weight;
  double binding_affinity;
  double binding_affinity2;

  TFBS() = default;

  TFBS(std::size_t gene_id, double weight, double binding_affinity)
      : gene_id(gene_id),
        weight(weight),
        binding_affinity(binding_affinity),
        binding_affinity2(binding_affinity * binding_affinity) {};
  TFBS(std::size_t gene_id, double weight, const Parameters &params)
    : TFBS(gene_id, weight, params.init_binding_affinity) {}

  static double random_weight(rng::RNG &rng);

  auto operator<=>(const TFBS &) const = default;
};

// TFBS serialization functions
inline void to_json(json &j, const TFBS &tfbs) {
  j = json{
    {"gene_id", tfbs.gene_id},
    {"weight", tfbs.weight},
    // Rename binding_affinity key to save space as this key occurs ALOT
    {"b", tfbs.binding_affinity}
  };
}

inline void from_json(const json &j, TFBS &tfbs) {
  j.at("gene_id").get_to(tfbs.gene_id);
  j.at("weight").get_to(tfbs.weight);
  j.at("b").get_to(tfbs.binding_affinity);

  // Recompute the binding affinity squared from the binding affinity  so we
  // don't have to save two fields for the binding affinity
  tfbs.binding_affinity2 = tfbs.binding_affinity * tfbs.binding_affinity;
}

class Gene {
 public:
  std::size_t id;
  double max_expr;
  double decay_rate;
  std::vector<TFBS> tfbss;
#ifdef USE_DIMERS
  // kon, koff pair
  std::optional<std::pair<double, double>> ks;
#endif

  constexpr static std::size_t TFBS_RESERVE_SIZE = 20;

  Gene() = default;

  Gene(std::size_t id, double max_expr, double decay_rate,
       std::vector<TFBS> tfbss)
      : id(id), max_expr(max_expr), decay_rate(decay_rate), tfbss(tfbss) {};

#ifdef USE_DIMERS
  // Constructor for a dimer gene
  Gene(std::size_t id, double max_expr, double decay_rate,
       std::vector<TFBS> tfbss, std::optional<std::pair<double, double>> ks)
      : id(id), max_expr(max_expr), decay_rate(decay_rate), tfbss(tfbss), ks(ks) {};
  // Constructor for initialising a gene when there are dimers
  Gene(std::size_t id, const Parameters &params)
    : Gene(id, params.init_max_expr, params.init_decay_rate, {}, std::nullopt) {
    if (Gene::is_dimer(id, params)) {
      // We are a dimer gene, initialise k_on and k_off
      this->ks = {params.init_dimer_assoc_rate, params.init_dimer_dissoc_rate};
    } else {
      this->tfbss.reserve(Gene::TFBS_RESERVE_SIZE);
    }
  }
#else
  // Constructor for initialising a gene when there are no dimers
  Gene(std::size_t id, const Parameters &params)
    : Gene(id, params.init_max_expr, params.init_decay_rate, {}) {
    this->tfbss.reserve(Gene::TFBS_RESERVE_SIZE);
  }
#endif

  [[nodiscard]] static bool is_dimer(
      [[maybe_unused]] const std::size_t gene_id,
      [[maybe_unused]] const Parameters &params) {
#ifndef USE_DIMERS
    return false;
#else
    return params.dimer_gene_ids.contains(gene_id);
#endif
  }

  auto operator<=>(const Gene &) const = default;
};

// Gene serialization functions
inline void to_json(json &j, const Gene &gene) {
  j = json{
    {"id", gene.id},
    // Rename max_expr key to save space
    {"e", gene.max_expr},
    // Rename decay_rate key to save space
    {"d", gene.decay_rate},
    {"tfbss", gene.tfbss}
  };

#ifdef USE_DIMERS
  if (gene.ks) {
    j["ks"] = *gene.ks;
  }
#endif
}

inline void from_json(const json &j, Gene &gene) {
  j.at("id").get_to(gene.id);
  j.at("e").get_to(gene.max_expr);
  j.at("d").get_to(gene.decay_rate);
  j.at("tfbss").get_to(gene.tfbss);

#ifdef USE_DIMERS
  if (j.count("ks")) {
    gene.ks = j.at("ks").get<std::pair<double, double>>();
  }
#endif
}

// A mutation is defined by the type of mutation and, optionally, its associated
// gene type
typedef std::tuple<MutationType, std::size_t> Mutation;

class LinearGenome {
 public:
  std::vector<Gene> chromosome;
  std::size_t n_genes{0};
  std::size_t n_tfbs{0};
  std::size_t length{0};

  std::map<std::size_t, std::size_t> gene_id_counts;
  std::vector<std::vector<Mutation>> tracked_mutations;

  LinearGenome() {};
  LinearGenome(std::vector<Gene> chromosome)
    : chromosome(chromosome), n_genes(chromosome.size()) {
    for (const auto &gene : this->chromosome) {
      this->n_tfbs += gene.tfbss.size();
      this->gene_id_counts[gene.id]++;
    }

    this->length = this->n_genes + this->n_tfbs;
  }


  // Genotype methods
  void mutate(const Parameters &params, rng::RNG &rng);
  void init_random(const Parameters &params, rng::RNG &rng);
  void ancestry_callback();

  std::vector<GeneMutations> generate_genome_mutations(const Parameters &params,
                                                       rng::RNG &rng) const;
  void generate_mutate_gene_and_tfbs(const Gene &gene, GeneMutations &mutations,
                                     const Parameters &params,
                                     rng::RNG &rng) const;
  std::optional<MutationType> generate_mutation(
      const std::vector<std::tuple<double, MutationType>> &mutations,
      rng::RNG &rng) const;
  void apply_mutations(const std::vector<GeneMutations> &mutations,
                       const Parameters &params, rng::RNG &rng);

  // Prune types and functions
  struct GenePrune {
    std::size_t gene_idx;
    Gene gene;
  };
  struct TFBSPrune {
    std::size_t gene_idx;
    std::size_t tfbs_idx;
    TFBS tfbs;
  };

  typedef std::variant<GenePrune, TFBSPrune> Prune;

  std::vector<Prune> get_all_prunes() const;
  void apply_prune(const Prune &prune);
  void undo_prune(const Prune &prune);

  void mutate_gene_max_expr(Gene &gene, const Parameters &params,
                            rng::RNG &rng);
  void mutate_gene_decay_rate(Gene &gene, const Parameters &params,
                              rng::RNG &rng);
#ifdef USE_DIMERS
  void mutate_gene_assoc_rate(Gene &gene, const Parameters &params,
                              rng::RNG &rng);
  void mutate_gene_dissoc_rate(Gene &gene, const Parameters &params,
                               rng::RNG &rng);
#endif
  void mutate_tfbs_weight_rev(TFBS &tfbs);
  void mutate_tfbs_type_change(TFBS &tfbs, const Parameters &params,
                               rng::RNG &rng);
  void mutate_tfbs_binding_aff_change(TFBS &tfbs, const Parameters &params,
                                      rng::RNG &rng);
  void mutate_tfbs_delete(Gene &gene,
                          const std::vector<std::size_t> &deleted_tfbs);
  void mutate_gene_delete(const std::vector<std::size_t> &deleted_genes,
                          bool force_delete = false);
  void mutate_tfbs_duplicate(const std::vector<TFBS> &duplicated_tfbs,
                             const Parameters &params, rng::RNG &rng);
  void mutate_gene_duplicate(const std::vector<Gene> &duplicated_genes,
                             rng::RNG &rng);
  void mutate_whole_genome_duplicate(const Parameters &params);
  std::size_t mutate_tfbs_innovate(const Parameters &params, rng::RNG &rng);
  bool is_only_copy(std::size_t gene_id) const;

  auto operator<=>(const LinearGenome &) const = default;

 private:
  void track_genome_mutations(
      std::vector<Mutation> &mutation_tracker,
      const std::vector<GeneMutations> &genome_mutations) const;
};

// LinearGenome serialization
inline void to_json(json &j, const LinearGenome &genome) {
  j = json{
    {"chromosome", genome.chromosome},
    {"n_genes", genome.n_genes},
    {"n_tfbs", genome.n_tfbs},
    {"length", genome.length},
    {"mutations", genome.tracked_mutations}
  };
}

inline void from_json(const json &j, LinearGenome &genome) {
  j.at("chromosome").get_to(genome.chromosome);
  j.at("n_genes").get_to(genome.n_genes);
  j.at("n_tfbs").get_to(genome.n_tfbs);
  j.at("length").get_to(genome.length);
  // Tracked mutations should be empty and default-initialised

  // Rebuild gene id counts map
  for (const auto &gene : genome.chromosome) {
    genome.gene_id_counts[gene.id]++;
  }
}

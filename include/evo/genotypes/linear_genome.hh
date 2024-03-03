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

enum MutationType {
  GeneDuplication,
  GeneDeletion,
  GeneChangeMaxExpr,
  GeneChangeDecayRate,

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

  GeneMutations(std::size_t n_tfbs) {
    this->gene_mutation = {};

    std::vector<std::optional<MutationType>> tfbs_mutations(n_tfbs,
                                                            std::nullopt);
    this->tfbs_mutations = tfbs_mutations;
  }
};

struct TFBS {
  std::size_t gene_id;
  double weight;
  double binding_affinity;
  double binding_affinity2;

  TFBS() {}
  TFBS(std::size_t gene_id, double weight, double binding_affinity)
      : gene_id(gene_id),
        weight(weight),
        binding_affinity(binding_affinity),
        binding_affinity2(binding_affinity * binding_affinity){};
  TFBS(std::size_t gene_id, double weight, const Parameters &params);

  friend std::ostream &operator<<(std::ostream &out, const TFBS &tfbs);

  static double random_weight(rng::RNG &rng);
};

// Serialization
inline void to_json(json &j, const TFBS &tfbs) {
  j = json{
    {"gene_id", tfbs.gene_id},
    {"weight", tfbs.weight},
    {"b", tfbs.binding_affinity},
  };
}

inline void from_json(const json &j, TFBS &tfbs) {
  j.at("gene_id").get_to(tfbs.gene_id);
  j.at("weight").get_to(tfbs.weight);
  j.at("b").get_to(tfbs.binding_affinity);
  tfbs.binding_affinity2 = tfbs.binding_affinity * tfbs.binding_affinity;
}

struct Gene {
  std::size_t id;
  double max_expr;
  double decay_rate;
  std::vector<TFBS> tfbss;

  Gene() {}
  Gene(std::size_t id, double max_expr, double decay_rate,
       std::vector<TFBS> tfbss)
      : id(id), max_expr(max_expr), decay_rate(decay_rate), tfbss(tfbss){};
  Gene(std::size_t id, const Parameters &params);

  friend std::ostream &operator<<(std::ostream &out, const Gene &gene);

  static const std::size_t TFBS_RESERVE_SIZE = 20;
};

// Serialization
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(Gene, id, max_expr, decay_rate, tfbss)

// A mutation is defined by the type of mutation and, optionally, its associated
// gene type
typedef std::tuple<MutationType, std::size_t> Mutation;

class LinearGenome {
 public:
  std::vector<Gene> chromosome;
  std::size_t n_genes;
  std::size_t n_tfbs;
  std::size_t length;

  // Track the mutations that occur in the generations between save points
  std::vector<std::vector<Mutation>> tracked_mutations;

  LinearGenome() : n_genes(0), n_tfbs(0), length(0) {};
  LinearGenome(std::vector<Gene> chromosome);

  // Genotype methods
  void mutate(const Parameters &params, rng::RNG &rng);
  void init_random(const Parameters &params, rng::RNG &rng);
  void ancestry_callback();

  friend std::ostream &operator<<(std::ostream &out,
                                  const LinearGenome &genome);

  std::vector<GeneMutations> generate_genome_mutations(const Parameters &params,
                                                       rng::RNG &rng) const;
  void generate_mutate_gene_and_tfbs(const Gene &gene, GeneMutations &mutations,
                                     const Parameters &params,
                                     rng::RNG &rng) const;
  template <std::size_t N>
  std::optional<MutationType> generate_mutation(
      const std::array<std::tuple<double, MutationType>, N> &mutations,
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

 private:
  void mutate_gene_max_expr(Gene &gene, const Parameters &params,
                            rng::RNG &rng);
  void mutate_gene_decay_rate(Gene &gene, const Parameters &params,
                              rng::RNG &rng);
  void mutate_tfbs_weight_rev(TFBS &tfbs);
  void mutate_tfbs_type_change(TFBS &tfbs, const Parameters &params,
                               rng::RNG &rng);
  void mutate_tfbs_binding_aff_change(TFBS &tfbs, const Parameters &params,
                                      rng::RNG &rng);
  void mutate_tfbs_delete(Gene &gene,
                          const std::vector<std::size_t> &deleted_tfbs);
  void mutate_gene_delete(const std::vector<std::size_t> &deleted_genes);
  void mutate_tfbs_duplicate(std::vector<TFBS> &duplicated_tfbs, rng::RNG &rng);
  void mutate_gene_duplicate(std::vector<Gene> &duplicated_genes,
                             rng::RNG &rng);
  void mutate_whole_genome_duplicate();
  std::size_t mutate_tfbs_innovate(const Parameters &params, rng::RNG &rng);

  void track_genome_mutations(
      std::vector<Mutation> &mutation_tracker,
      const std::vector<GeneMutations> &genome_mutations) const;
};

// Serialization
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(
  LinearGenome,

  chromosome,
  n_genes,
  n_tfbs,
  length,
  tracked_mutations
)

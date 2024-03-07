#include "evo/parameters.hh"

inline void set_probabilities_zero(Parameters &params) {
  params.prob_gene_duplication = 0.0;
  params.prob_gene_deletion = 0.0;
  params.prob_gene_max_expr_change = 0.0;
  params.prob_gene_decay_change = 0.0;
  params.prob_gene_dimer_association_change = 0.0;
  params.prob_gene_dimer_dissociation_change = 0.0;
  params.prob_tfbs_weight_rev = 0.0;
  params.prob_tfbs_duplication = 0.0;
  params.prob_tfbs_deletion = 0.0;
  params.prob_tfbs_type_change = 0.0;
  params.prob_tfbs_binding_aff_change = 0.0;
  params.prob_tfbs_innovation = 0.0;
  params.prob_whole_genome_duplication = 0.0;
}

inline void disable_dimers(Parameters &params) {
  params.dimer_gene_ids = {};
  params.dimer_reactions = {};
}

inline void set_all_genes_to_dimer(Parameters &params) {
  for (std::size_t i = 0; i < params.n_gene_types; i++) {
    params.dimer_reactions.push_back({0, 0, i});
    params.dimer_gene_ids.insert(i);
  }
}


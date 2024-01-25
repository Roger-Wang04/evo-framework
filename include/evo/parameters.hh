#pragma once

#include <cstddef>

struct Parameters {
  // Linear Genome GPM paramters
  std::size_t n_gene_types;
  std::size_t n_avg_initial_tfbs;
  double init_max_expr;
  double init_decay_rate;
  double init_binding_affinity;

  // Min/max values
  double max_gene_max_expr;
  double min_gene_max_expr;
  double max_gene_decay;
  double min_gene_decay;
  double max_tfbs_binding_aff;
  double min_tfbs_binding_aff;

  // Linear genome mutation parameters
  double prob_gene_duplication;
  double prob_gene_deletion;
  double prob_gene_max_expr_change;
  double prob_gene_decay_change;
  double prob_tfbs_weight_rev;
  double prob_tfbs_duplication;
  double prob_tfbs_deletion;
  double prob_tfbs_type_change;
  double prob_tfbs_binding_aff_change;
  double prob_tfbs_innovation;

  // Mutation std
  double std_gene_max_expr;
  double std_gene_decay;
  double std_tfbs_binding_aff;

  Parameters();
};

inline Parameters::Parameters() {
  this->n_gene_types = 12;
  this->n_avg_initial_tfbs = 2;
  this->init_max_expr = 25.0;
  this->init_decay_rate = 0.2;
  this->init_binding_affinity = 40.0;

  // Min/max values
  this->max_gene_max_expr = 80.0;
  this->min_gene_max_expr = 5.0;
  this->max_gene_decay = 0.9;
  this->min_gene_decay = 0.05;
  this->max_tfbs_binding_aff = 100.0;
  this->min_tfbs_binding_aff = 5.0;

  // Linear genome mutation parameters
  this->prob_gene_duplication = 0.006;
  this->prob_gene_deletion = 0.009;
  this->prob_gene_max_expr_change = 0.0015;
  this->prob_gene_decay_change = 0.0015;
  this->prob_tfbs_weight_rev = 0.0006;
  this->prob_tfbs_duplication = 0.0015;
  this->prob_tfbs_deletion = 0.0021;
  this->prob_tfbs_type_change = 0.0006;
  this->prob_tfbs_binding_aff_change = 0.006;
  this->prob_tfbs_innovation = 0.0004;

  // Mutation std
  this->std_gene_max_expr = 5.0;
  this->std_gene_decay = 0.01;
  this->std_tfbs_binding_aff = 10.0;
}

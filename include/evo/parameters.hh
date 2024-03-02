#pragma once

#include <cstddef>
#include <thirdparty/json.hpp>
#include <unordered_set>

using json = nlohmann::json;

struct Parameters {
  // Evolutionary parameters
  std::size_t pop_size;
  std::size_t n_generations;
  std::size_t freq_save_data;

  // Development parameters
  std::size_t n_dev_steps;
  std::size_t fitness_n_dev_steps;
  std::size_t n_dev_cells;
  double diffusion_coeff;
  double protein_decay;
  double k_pigment;

  std::size_t n_morphologies;
  std::string morphology_database;

  // Petal morphology params
  double c_x;
  double c_y;
  double c_r;
  double e_x;
  double e_y;
  double e_r;

  // Integration
  double dt;
  // We also save dt/24.0 to save FLOPs down the road in our Runge Kutta
  // integration
  double dt_over_24;
  // Likewise, a constant part of the RK4 expression when the decay rate is
  // constant
  double dd_prod;

  // Linear Genome GPM paramters
  std::size_t n_gene_types;
  std::size_t n_diff_gene_types;
  std::size_t n_signal_gene_types;
  std::unordered_set<std::size_t> phenotype_gene_ids;
  std::unordered_set<std::size_t> morphogen_gene_ids;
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
  double prob_whole_genome_duplication;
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
  // Evolutionary parameters
  this->pop_size = 1000;
  this->n_generations = 100;
  this->freq_save_data = 10;

  // Development parameters
  this->n_dev_steps = 700;
  this->fitness_n_dev_steps = 200;
  this->n_dev_cells = 320;
  this->diffusion_coeff = 5.0;
  this->protein_decay = 0.2;
  this->k_pigment = 0.01;

  this->n_morphologies = 500;
  this->morphology_database = "./databases/petal_database_320_voronoi_n500";

  // Petal morphology params
  this->c_x = 40;
  this->c_y = 40;
  this->c_r = 40;
  this->e_x = 40;
  this->e_y = 0;
  this->e_r = 33;

  // Integration
  this->dt = 0.2;
  this->dt_over_24 = this->dt / 24.0;
  // Constant part of RK4 expression for calculating change in protein. See
  // math.hh for more information
  double dd = this->dt * this->protein_decay;
  this->dd_prod = this->dt_over_24 * (dd * (dd * (dd - 4) + 12) - 24);

  this->n_gene_types = 12;
  this->n_diff_gene_types = 3;
  this->n_signal_gene_types = 3;
  this->phenotype_gene_ids = {7, 8};
  this->morphogen_gene_ids = {0};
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
  this->prob_whole_genome_duplication = 0.0;  // 0.001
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

// Serialization setup --- each field in Parameters should be present here as
// well
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(
  Parameters,

  pop_size,
  n_generations,
  freq_save_data,

  n_morphologies,
  morphology_database,

  c_x,
  c_y,
  c_r,
  e_x,
  e_y,
  e_r,

  n_dev_steps,
  fitness_n_dev_steps,
  n_dev_cells,
  diffusion_coeff,
  protein_decay,
  k_pigment,

  dt,
  // NOTE: we don't serialize dt_over_24 and dd_prod as they're computed from
  // dt

  n_gene_types,
  n_diff_gene_types,
  n_signal_gene_types,
  phenotype_gene_ids,
  morphogen_gene_ids,
  n_avg_initial_tfbs,
  init_max_expr,
  init_decay_rate,
  init_binding_affinity,

  max_gene_max_expr,
  min_gene_max_expr,
  max_gene_decay,
  min_gene_decay,
  max_tfbs_binding_aff,
  min_tfbs_binding_aff,

  prob_gene_duplication,
  prob_gene_deletion,
  prob_gene_max_expr_change,
  prob_gene_decay_change,
  prob_whole_genome_duplication,
  prob_tfbs_weight_rev,
  prob_tfbs_duplication,
  prob_tfbs_deletion,
  prob_tfbs_type_change,
  prob_tfbs_binding_aff_change,
  prob_tfbs_innovation,

  std_gene_max_expr,
  std_gene_decay,
  std_tfbs_binding_aff
)

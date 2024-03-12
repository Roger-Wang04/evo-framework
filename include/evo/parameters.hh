#pragma once

#include <cstddef>
#include <thirdparty/json.hpp>
#include <unordered_set>
#include <loguru.hpp>

// Comment/uncomment these preprocessor lines to disable/enable dimers,
// respectively
// #ifndef USE_DIMERS
// #define USE_DIMERS
// #endif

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
  std::vector<std::tuple<std::size_t, std::size_t, std::size_t>>
      dimer_reactions;
  std::unordered_set<std::size_t> dimer_gene_ids;
  std::size_t constitutive_gene_type;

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
  double init_dimer_assoc_rate;
  double init_dimer_dissoc_rate;
  double init_binding_affinity;

  // Min/max values
  double max_gene_max_expr;
  double min_gene_max_expr;
  double max_gene_decay;
  double min_gene_decay;
  double max_gene_dimer_assoc_dissoc;
  double min_gene_dimer_assoc_dissoc;
  double max_tfbs_binding_aff;
  double min_tfbs_binding_aff;

  // Linear genome mutation parameters
  double prob_gene_duplication;
  double prob_gene_deletion;
  double prob_gene_max_expr_change;
  double prob_gene_decay_change;
  double prob_gene_dimer_association_change;
  double prob_gene_dimer_dissociation_change;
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
  double std_gene_dimer_assoc_dissoc;

  Parameters();
};

inline Parameters::Parameters() {
  // Evolutionary parameters
  this->pop_size = 1000;
  this->n_generations = 20000;
  this->freq_save_data = 100;

  // Development parameters
  this->n_dev_steps = 700;
  this->fitness_n_dev_steps = 200;
  this->n_dev_cells = 320;
  this->diffusion_coeff = 5.0;
  this->protein_decay = 0.2;
  this->k_pigment = 0.01;
  // NOTE: dimer reactions will only be enabled if USE_DIMERS is definied
  // (see top of this file, or pass as compilation flag)
  this->dimer_reactions = {
    {9, 10, 11}  // Heterodimer reaction: 9 + 10 <-> 11
  };
  // Automatically track what gene ids are dimers
  for (const auto &[_a, _b, dimer_gene] : this->dimer_reactions) {
    this->dimer_gene_ids.insert(dimer_gene);
  }
  this->constitutive_gene_type = 0; // 0 is the morphogen gene

  this->n_morphologies = 1000;
  this->morphology_database = "./databases/petal_database_320_voronoi_n1000";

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
  this->dd_prod = this->dt_over_24 * (dd * (dd * (dd - 4.0) + 12.0) - 24.0);

  this->n_gene_types = 12;
  this->n_diff_gene_types = 3;
  this->n_signal_gene_types = 3;
  this->phenotype_gene_ids = {7, 8};
  this->morphogen_gene_ids = {0};
  this->n_avg_initial_tfbs = 2;
  this->init_max_expr = 25.0;
  this->init_decay_rate = 0.2;
  this->init_dimer_assoc_rate = 0.005;
  this->init_dimer_dissoc_rate = 0.001;
  this->init_binding_affinity = 40.0;

  // Min/max values
  this->max_gene_max_expr = 80.0;
  this->min_gene_max_expr = 5.0;
  this->max_gene_decay = 0.9;
  this->min_gene_decay = 0.05;
  // NOTE: Dimer association and dissociation parameters are very sensitive to
  // numerical instability due to the stiffness of the dimer equations.
  // With dt = 0.2, these min/max values are stable for most realistically
  // achievable protein values.
  this->max_gene_dimer_assoc_dissoc = 0.01;
  this->min_gene_dimer_assoc_dissoc = 0.00001;
  this->max_tfbs_binding_aff = 100.0;
  this->min_tfbs_binding_aff = 5.0;

  // Linear genome mutation parameters
  this->prob_gene_duplication = 0.002;
  this->prob_gene_deletion = 0.003;
  this->prob_gene_max_expr_change = 0.0005;
  this->prob_gene_decay_change = 0.0005;
  this->prob_gene_dimer_association_change = 0.0005;
  this->prob_gene_dimer_dissociation_change = 0.0005;
  this->prob_whole_genome_duplication = 0.0;  // 0.0001
  this->prob_tfbs_weight_rev = 0.0002;
  this->prob_tfbs_duplication = 0.00055;  // 0.0005
  this->prob_tfbs_deletion = 0.00075;
  this->prob_tfbs_type_change = 0.0002;
  this->prob_tfbs_binding_aff_change = 0.002;
  this->prob_tfbs_innovation = 0.00004;

  // Mutation std
  this->std_gene_max_expr = 5.0;
  this->std_gene_decay = 0.01;
  this->std_gene_dimer_assoc_dissoc = 0.002;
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
  dimer_reactions,
  dimer_gene_ids,
  constitutive_gene_type,

  dt,
  dt_over_24,
  dd_prod,

  n_gene_types,
  n_diff_gene_types,
  n_signal_gene_types,
  phenotype_gene_ids,
  morphogen_gene_ids,
  n_avg_initial_tfbs,
  init_max_expr,
  init_decay_rate,
  init_dimer_assoc_rate,
  init_dimer_dissoc_rate,
  init_binding_affinity,

  max_gene_max_expr,
  min_gene_max_expr,
  max_gene_decay,
  min_gene_decay,
  max_gene_dimer_assoc_dissoc,
  min_gene_dimer_assoc_dissoc,
  max_tfbs_binding_aff,
  min_tfbs_binding_aff,

  prob_gene_duplication,
  prob_gene_deletion,
  prob_gene_max_expr_change,
  prob_gene_decay_change,
  prob_gene_dimer_association_change,
  prob_gene_dimer_dissociation_change,
  prob_whole_genome_duplication,
  prob_tfbs_weight_rev,
  prob_tfbs_duplication,
  prob_tfbs_deletion,
  prob_tfbs_type_change,
  prob_tfbs_binding_aff_change,
  prob_tfbs_innovation,

  std_gene_max_expr,
  std_gene_decay,
  std_gene_dimer_assoc_dissoc,
  std_tfbs_binding_aff
)

inline Parameters json_patch_parameters(const Parameters &params,
    const json &patch) {
  json current_params_json = params;

  LOG_S(INFO) << "Applying JSON merge patch to parameters: " << patch;

  for (const auto &[key, value] : patch.items()) {
    if (!current_params_json.contains(key)) {
      LOG_S(ERROR) << "Parameter " << key << " does not exist. Exiting";
      exit(-1);
    }
  }

  current_params_json.merge_patch(patch);

  return current_params_json;
}

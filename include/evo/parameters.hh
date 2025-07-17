#pragma once

#include <cstddef>
#include <loguru.hpp>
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
  bool fitness_fixed_bullseye;
  std::size_t n_dev_cells;
  double diffusion_coeff;
  double protein_decay;
  double k_pigment;
  double KM_pigment;
  double KHp4;
  double init_substrate_conc;
  std::vector<std::tuple<std::size_t, std::size_t, std::size_t>> dimer_reactions;
  std::unordered_set<std::size_t> dimer_gene_ids;
  std::size_t constitutive_gene_type;
  double constitutive_gene_conc;
  bool use_housekeeping_gene;
  std::size_t housekeeping_gene_type;
  double housekeeping_gene_initial_conc;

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

  // Fitness penalties. No penalty by default
  double per_gene_penalty = 0.0;
  double per_tfbs_penalty = 0.0;

  // Linear Genome GPM paramters
  std::size_t n_gene_types;
  std::size_t n_diff_gene_types;
  std::size_t n_signal_gene_types;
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


  // Pigment enzyme kinetics
  double k_cat_antho;
  double k_cat_flavo;
  double Km_pigment;

  Parameters();
};

inline Parameters::Parameters() {
  // Evolutionary parameters
  pop_size = 1000;
  n_generations = 30000;
  freq_save_data = 100;

  // Development parameters
  n_dev_steps = 700;
  fitness_n_dev_steps = 200;
  fitness_fixed_bullseye = false;
  n_dev_cells = 320;
  diffusion_coeff = 5.0;
  protein_decay = 0.2;
  k_pigment = 50.0;  // effective rate constant, units concentration/time
  KM_pigment = 200.0;
  KHp4 = std::pow(200.0, 4);  // 200^4
  init_substrate_conc = 600.0;
  // NOTE: dimer reactions will only be enabled if USE_DIMERS is definied
  // (see top of this file, or pass as compilation flag)
  dimer_reactions = {
      {9, 10, 7}  // Heterodimer reaction: 9 + 10 <-> 7
  };
  // Automatically track what gene ids are dimers
  for (const auto &[_a, _b, dimer_gene] : dimer_reactions) {
    dimer_gene_ids.insert(dimer_gene);
  }
  constitutive_gene_type = 0;  // 0 is the morphogen gene
  constitutive_gene_conc = 600.0;
  use_housekeeping_gene = false;
  housekeeping_gene_type = 11;
  housekeeping_gene_initial_conc = 200.0;

  n_morphologies = 1000;
  morphology_database = "./databases/petal_database_320_voronoi_n1000_gradient";

  // Petal morphology params
  c_x = 40;
  c_y = 40;
  c_r = 40;
  e_x = 40;
  e_y = 0;
  e_r = 33;

  // Integration
  dt = 0.2;

  n_gene_types = 12;
  n_diff_gene_types = 3;
  n_signal_gene_types = 3;
  n_avg_initial_tfbs = 2;
  init_max_expr = 25.0;
  init_decay_rate = 0.2;
  init_dimer_assoc_rate = 0.005;
  init_dimer_dissoc_rate = 0.001;
  init_binding_affinity = 40.0;

  // Min/max values
  max_gene_max_expr = 80.0;
  min_gene_max_expr = 5.0;
  max_gene_decay = 0.9;
  min_gene_decay = 0.05;
  max_gene_dimer_assoc_dissoc = 0.1;
  min_gene_dimer_assoc_dissoc = 0.00001;
  max_tfbs_binding_aff = 100.0;
  min_tfbs_binding_aff = 5.0;

  // Linear genome mutation parameters
  prob_gene_duplication = 0.004;
  prob_gene_deletion = 0.006;
  prob_gene_max_expr_change = 0.001;
  prob_gene_decay_change = 0.001;
  prob_gene_dimer_association_change = 0.001;
  prob_gene_dimer_dissociation_change = 0.001;
  prob_whole_genome_duplication = 0.0;  // 0.0001
  prob_tfbs_weight_rev = 0.0004;
  prob_tfbs_duplication = 0.0011;  // 0.0005
  prob_tfbs_deletion = 0.0015;
  prob_tfbs_type_change = 0.0004;
  prob_tfbs_binding_aff_change = 0.004;
  prob_tfbs_innovation = 0.0004 * 80.0;

  // Mutation std
  std_gene_max_expr = 5.0;
  std_gene_decay = 0.01;
  std_gene_dimer_assoc_dissoc = 0.002;
  std_tfbs_binding_aff = 10.0;

  // Pigment enzyme kinetics
  k_cat_antho = 0.30;  // effective rate constant, units concentration/time
  k_cat_flavo = 0.30;  // effective rate constant, units concentration/time
  Km_pigment = 60.0;  // Michaelis-Menten constant

}


// Serialization setup --- each field in Parameters should be present here as
// well
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE_WITH_DEFAULT(
    Parameters,

    pop_size, n_generations, freq_save_data,

    n_morphologies, morphology_database,

    c_x, c_y, c_r, e_x, e_y, e_r,

    n_dev_steps, fitness_n_dev_steps, fitness_fixed_bullseye, n_dev_cells,
    diffusion_coeff, protein_decay, k_pigment, KM_pigment, KHp4, init_substrate_conc,
    dimer_reactions, dimer_gene_ids, constitutive_gene_type, constitutive_gene_conc,
    use_housekeeping_gene, housekeeping_gene_type, housekeeping_gene_initial_conc,

    dt,

    per_gene_penalty, per_tfbs_penalty,

    n_gene_types, n_diff_gene_types, n_signal_gene_types, n_avg_initial_tfbs,
    init_max_expr, init_decay_rate, init_dimer_assoc_rate, init_dimer_dissoc_rate,
    init_binding_affinity,

    max_gene_max_expr, min_gene_max_expr, max_gene_decay, min_gene_decay,
    max_gene_dimer_assoc_dissoc, min_gene_dimer_assoc_dissoc, max_tfbs_binding_aff,
    min_tfbs_binding_aff,

    prob_gene_duplication, prob_gene_deletion, prob_gene_max_expr_change,
    prob_gene_decay_change, prob_gene_dimer_association_change,
    prob_gene_dimer_dissociation_change, prob_whole_genome_duplication,
    prob_tfbs_weight_rev, prob_tfbs_duplication, prob_tfbs_deletion,
    prob_tfbs_type_change, prob_tfbs_binding_aff_change, prob_tfbs_innovation,

    std_gene_max_expr, std_gene_decay, std_gene_dimer_assoc_dissoc,
    std_tfbs_binding_aff,

    k_cat_antho, k_cat_flavo, Km_pigment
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

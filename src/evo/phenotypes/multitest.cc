#include "evo/phenotypes/multitest.hh"

#include <loguru.hpp>

#include "evo/parameters.hh"

constexpr static std::size_t STRIPE_GENE_TYPE = 9;

MultiTestPhenotype::MultiTestPhenotype(const Genotype &genotype,
                                       const Parameters &params, rng::RNG &rng)
    : phenotypes({PetalPhenotype(genotype, params, rng),
                  PetalPhenotype(genotype, params, rng)}) {
  this->phenotypes[1].set_morphology(phenotypes[0].morphology_id, params);
}

void MultiTestPhenotype::pre_run(const Parameters &params) {
  PetalPhenotype::pre_run(params);
}

void MultiTestPhenotype::pre_run_thread(const Parameters &params) {
  PetalPhenotype::pre_run_thread(params);
}

void MultiTestPhenotype::determine_fitness(const Parameters &params, rng::RNG &rng) {
  fitness[0] = this->determine_fitness_a(params, rng);
  fitness[1] = this->determine_fitness_b(params, rng);
}

// Fitness A is a bullseye pattern as implemented by PetalPhenotype
double MultiTestPhenotype::determine_fitness_a(const Parameters &params,
                                               rng::RNG &rng) {
  this->phenotypes[0].determine_fitness(params, rng);
  return this->phenotypes[0].fitness;
}

// Fitness A is a bullseye pattern as implemented by PetalPhenotype
double MultiTestPhenotype::determine_fitness_b(const Parameters &params,
                                               rng::RNG &rng) {
  // This fitness works on phenotype B
  auto &p = this->phenotypes[1];

  p.set_initial_gene_states(params, rng);

  // change morphogen for this phenotype -> morphogen is center cell
  p.constitutive_cells = {
      std::make_tuple(params.n_dev_cells / 2.0,
                      std::get<1>(p.constitutive_cells[0])),
  };

  PetalPhenotype::Solver solver;
  p.configure_solver(solver);

  Eigen::MatrixXd b(params.n_dev_cells, p.diffusing_gene_ids.size());

  double running_fitness = 0.0;

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
#ifdef USE_STOCHASTIC_DIFF
    p.intracellular_dynamics_stoch(params, rng);
#else
    p.intracellular_dynamics(params);
#endif

    p.diffusion(params, b, solver);

    // Sample fitness between time points params.n_dev_steps -
    // params.fitness_n_dev_steps, and params.n_dev_steps
    if (i > params.n_dev_steps - params.fitness_n_dev_steps) {
      // If it's the first step in which we calculate fitness, calculate the
      // morphology target
      if (i == params.n_dev_steps - params.fitness_n_dev_steps + 1) {
        this->determine_stripe_wavelength_and_offset(params);
      }

      running_fitness += this->stripe_fitness(
          params, this->optimal_stripe_wavelength, this->optimal_stripe_offset);
    }
  }

  return running_fitness / (double)params.fitness_n_dev_steps;
}

void MultiTestPhenotype::determine_stripe_wavelength_and_offset(
    const Parameters &params) {
  const std::size_t max_wavelength = (params.n_dev_cells / 2) - 1;
  std::size_t best_wavelength = 0;
  std::size_t best_offset = 0;
  double best_fitness = std::numeric_limits<double>::lowest();

  for (std::size_t wavelength = 2; wavelength < max_wavelength; wavelength++) {
    for (std::size_t offset = 0; offset < wavelength; offset++) {
      double wl_off_fitness = this->stripe_fitness(params, wavelength, offset);

      if (wl_off_fitness > best_fitness) {
        best_fitness = wl_off_fitness;
        best_wavelength = wavelength;
        best_offset = offset;
      }
    }
  }

  this->optimal_stripe_wavelength = best_wavelength;
  this->optimal_stripe_offset = best_offset;
}

double MultiTestPhenotype::stripe_fitness(const Parameters &params,
                                          std::size_t wavelength,
                                          std::size_t offset) {
  constexpr static double EXPRESSION_TARGET_CONC = 200.0;

  // This fitness works on phenotype B
  const auto &p = this->phenotypes[1];

  double stripe_fitness = 0.0;
  std::size_t n_on_cells = 0;

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const auto stripe = p.protein_states[STRIPE_GENE_TYPE][n];

    const bool on = (n + offset) % wavelength < (wavelength / 2.0);

    if (on) {
      // Should be on, measure how well the gene is expressed compared with the
      // target
      stripe_fitness +=
          1 - dist_to_target(stripe, EXPRESSION_TARGET_CONC, EXPRESSION_TARGET_CONC);
      n_on_cells++;
    } else {
      // Should be off, penalise if expressed when it shouldn't be
      stripe_fitness -= dist_to_target(stripe, 0.0, EXPRESSION_TARGET_CONC);
    }
  }

  return std::pow(100, stripe_fitness / (double)n_on_cells);
}

json MultiTestPhenotype::json_verbose() const {
  json phenotype = *this;

  std::array<PetalPhenotype::CellsConcentrations, N_OBJECTIVES> protein_states;
  for (std::size_t i = 0; i < N_OBJECTIVES; i++) {
    protein_states[i] = this->phenotypes[i].protein_states;
  }

  phenotype["protein_states"] = protein_states;

  return phenotype;
}

#include "evo/phenotypes/petal/petal.hh"
#include "test_utils.hh"

#include <gtest/gtest.h>

TEST(PetalPhenotype, ActivatingAndInhibitingExpressions) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);
  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  // Create sample genome
  std::vector<Gene> chromosome = {
    Gene(0, 25.0, 25.0, {
      TFBS(0, 1.0, 5.0)
    }),
    Gene(3, 25.0, 25.0, {
      TFBS(0, 1.0, 5.0)
    }),
    Gene(11, 25.0, 25.0, {
      TFBS(3, 1.0, 5.0),
    }),
    Gene(10, 25.0, 25.0, {
      TFBS(3, -1.0, 5.0),
      TFBS(11, -1.0, 5.0)
    }),
  };
  LinearGenome genome(chromosome);

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal;
  petal.from_genotype(genome, params, RNG);

  petal.determine_fitness(params);

  // Genes which should have non-zero protein concentrations as they have an activating
  // path from the morphogen
  std::vector<std::size_t> activated_gene_types = {0, 3, 11};

  for (const auto g : activated_gene_types) {
    double protein_sum = std::reduce(petal.protein_states[g].begin(), petal.protein_states[g].end());
    EXPECT_NE(protein_sum, 0.0);
  }

  // Genes which should have zero protein concentrations
  std::vector<std::size_t> nonactivated_gene_types = {1, 2, 4, 5, 6, 7, 8, 9, 10};

  for (const auto g : nonactivated_gene_types) {
    double protein_sum = std::reduce(petal.protein_states[g].begin(), petal.protein_states[g].end());
    EXPECT_EQ(protein_sum, 0.0);
  }
}

TEST(PetalPhenotype, DiffusionMassBalance) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);
  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  // Create genome with only gene 0 (diffusing morphogen)
  std::vector<Gene> chromosome = {
    Gene(0, 25.0, 25.0, {})
  };
  LinearGenome genome(chromosome);

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal;
  petal.from_genotype(genome, params, RNG);

  // Diffusion requirements
  PetalPhenotype::solver solver;
  solver.analyzePattern(petal.morphology.diffusion_laplacians[0]);
  solver.factorize(petal.morphology.diffusion_laplacians[0]);

  Eigen::MatrixXd b(params.n_dev_cells, 1);

  // First get some morphogen transcription and translation
  for (std::size_t t = 0; t < 100; t++) {
    petal.intracellular_dynamics(params);
  }

  double morphogen_total_conc = 0.0;

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    morphogen_total_conc += petal.protein_states[0][n] * petal.morphology.cells[n].area;
  }

  // Diffuse the morphogen
  for (std::size_t t = 0; t < 100; t++) {
    petal.diffusion(params, b, solver);
    double conc_after_diffusion = 0.0;
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      conc_after_diffusion += petal.protein_states[0][n] * petal.morphology.cells[n].area;
    }

    double delta = std::abs(conc_after_diffusion - morphogen_total_conc);

    // Ensure the total mass stays equal throughout diffusion
    EXPECT_LT(delta, 1e-9);
  }
}

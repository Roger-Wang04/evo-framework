#include "evo/genotypes/linear_genome.hh"
#include "analyse-bin/prune.hh"

#include <gtest/gtest.h>

rng::RNG RNG = rng::init_seeded_rng(11);

void test_genome_statistics_correct(const LinearGenome &genome) {
  std::size_t n_genes = 0;
  std::size_t n_tfbs = 0;
  std::size_t length = 0;

  for (const auto &gene : genome.chromosome) {
    n_genes += 1;
    length += 1;

    n_tfbs += gene.tfbss.size();
    length += gene.tfbss.size();
  }

  EXPECT_EQ(genome.n_genes, n_genes);
  EXPECT_EQ(genome.n_tfbs, n_tfbs);
  EXPECT_EQ(genome.length, length);
}

void test_evolvable_bounds(const LinearGenome &genome, const Parameters &params) {
  // The gene ids, max_exprs, and decay_rate should be within the correct range
  for (const auto &gene : genome.chromosome) {
    EXPECT_LT(gene.id, params.n_gene_types);
    EXPECT_GE(gene.id, 0);

    EXPECT_LT(gene.max_expr, params.max_gene_max_expr);
    EXPECT_GE(gene.max_expr, params.min_gene_max_expr);

    EXPECT_LT(gene.decay_rate, params.max_gene_decay);
    EXPECT_GE(gene.decay_rate, params.min_gene_decay);

    // Likewise for TFBS ids and binding affinities
    for (const auto &tfbs : gene.tfbss) {
      EXPECT_LT(tfbs.gene_id, params.n_gene_types);
      EXPECT_GE(tfbs.gene_id, 0);

      EXPECT_LT(tfbs.binding_affinity, params.max_tfbs_binding_aff);
      EXPECT_GE(tfbs.binding_affinity, params.min_tfbs_binding_aff);
    }
  }
}

void set_probabilities_zero(Parameters &params) {
  params.prob_gene_duplication = 0.0;
  params.prob_gene_deletion = 0.0;
  params.prob_gene_max_expr_change = 0.0;
  params.prob_gene_decay_change = 0.0;
  params.prob_tfbs_weight_rev = 0.0;
  params.prob_tfbs_duplication = 0.0;
  params.prob_tfbs_deletion = 0.0;
  params.prob_tfbs_type_change = 0.0;
  params.prob_tfbs_binding_aff_change = 0.0;
  params.prob_tfbs_innovation = 0.0;
  params.prob_whole_genome_duplication = 0.0;
}

TEST(LinearGenome, AverageTFBSRandomInitalisation) {
  Parameters params;

  double cum_avg_n_tfbs = 0;

  const std::size_t REPETITIONS = 50000;

  for (std::size_t i = 0; i < REPETITIONS; i++) {
    LinearGenome genome;
    genome.init_random(params, RNG);

    test_genome_statistics_correct(genome);

    // The gene ids, max_exprs, and decay_rate should be within the correct range
    test_evolvable_bounds(genome, params);

    std::size_t cum_n_tfbs_sum = 0;
    for (const auto &gene : genome.chromosome) {
      cum_n_tfbs_sum += gene.tfbss.size();
    }

    cum_avg_n_tfbs += (double)cum_n_tfbs_sum/(double)genome.n_genes;
  }

  // The average number of TFBS per gene should approach params.n_avg_initial_tfbs
  const double avg_n_tfbs_per_gene = cum_avg_n_tfbs / (double)REPETITIONS;
  const double delta_n_tfbs_per_gene = std::abs(params.n_avg_initial_tfbs - avg_n_tfbs_per_gene);
  EXPECT_LT(delta_n_tfbs_per_gene, 1.0e-3);
}

TEST(LinearGenome, MutationsBoundsCorrect) {
  Parameters params;

  const std::size_t N_MUTATIONS = 50000;

  LinearGenome genome;
  genome.init_random(params, RNG);

  for (std::size_t i = 0; i < N_MUTATIONS; i++) {
    genome.mutate(params, RNG);

    // Ensure that evolvable variables remain in the correct bounds and that the
    // genome statistics get updated correctly
    test_genome_statistics_correct(genome);
    test_evolvable_bounds(genome, params);
  }
}

TEST(LinearGenome, MutationRatesCorrect) {
  Parameters params;

  // Increase the probabilities so we need fewer repetitions for a good sample
  params.prob_gene_duplication = 0.01;
  params.prob_gene_deletion = 0.02;
  params.prob_gene_max_expr_change = 0.03;
  params.prob_gene_decay_change = 0.04;
  params.prob_tfbs_weight_rev = 0.05;
  params.prob_tfbs_duplication = 0.06;
  params.prob_tfbs_deletion = 0.07;
  params.prob_tfbs_type_change = 0.08;
  params.prob_tfbs_binding_aff_change = 0.09;
  params.prob_tfbs_innovation = 0.095;

  const std::size_t REPETITIONS = 3e5;

  std::map<MutationType, std::size_t> mutation_counts = {
    {MutationType::GeneDuplication, 0},
    {MutationType::GeneDeletion, 0},
    {MutationType::GeneChangeMaxExpr, 0},
    {MutationType::GeneChangeDecayRate, 0},

    {MutationType::TFBSReverseWeight, 0},
    {MutationType::TFBSDuplication, 0},
    {MutationType::TFBSDeletion, 0},
    {MutationType::TFBSChangeType, 0},
    {MutationType::TFBSChangeBindingAffinity, 0}
  };

  LinearGenome genome;
  genome.init_random(params, RNG);

  for (std::size_t i = 0; i < REPETITIONS; i++) {
    std::vector<GeneMutations> mutations = genome.generate_genome_mutations(params, RNG);

    for (const auto &gene_mutations : mutations) {
      if (auto gene_mutation = gene_mutations.gene_mutation) {
        mutation_counts[*gene_mutation] += 1;
      }

      for (const auto &tfbs_mutation : gene_mutations.tfbs_mutations) {
        if (auto mutation = tfbs_mutation) {
          mutation_counts[*mutation] += 1;
        }
      }
    }
  }

  const std::size_t n_genes = genome.n_genes;
  const std::size_t n_tfbs = genome.n_tfbs;

  std::map<MutationType, double> expected_mutation_rates = {
    {MutationType::GeneDuplication, params.prob_gene_duplication * n_genes},
    {MutationType::GeneDeletion, params.prob_gene_deletion * n_genes},
    {MutationType::GeneChangeMaxExpr, params.prob_gene_max_expr_change * n_genes},
    {MutationType::GeneChangeDecayRate, params.prob_gene_decay_change * n_genes},

    {MutationType::TFBSReverseWeight, params.prob_tfbs_weight_rev * n_tfbs},
    {MutationType::TFBSDuplication, params.prob_tfbs_duplication * n_tfbs},
    {MutationType::TFBSDeletion, params.prob_tfbs_deletion * n_tfbs},
    {MutationType::TFBSChangeType, params.prob_tfbs_type_change * n_tfbs},
    {MutationType::TFBSChangeBindingAffinity, params.prob_tfbs_binding_aff_change * n_tfbs}
  };

  for (const auto &[key, expected_mutation_rate] : expected_mutation_rates) {
    const double mutation_occured_rate = mutation_counts[key]/(double)REPETITIONS;
    const double delta = std::abs(mutation_occured_rate - expected_mutation_rate);
    EXPECT_LT(delta, 5.0e-3) << key;
  }
}

TEST(LinearGenome, GeneDuplication) {
  Parameters params;
  set_probabilities_zero(params);
  params.prob_gene_duplication = 1.0;

  LinearGenome genome;
  genome.init_random(params, RNG);

  const std::size_t initial_n_genes = genome.n_genes;
  const std::size_t initial_n_tfbs = genome.n_tfbs;
  const std::size_t initial_length = genome.length;

  std::vector<GeneMutations> mutations = genome.generate_genome_mutations(params, RNG);

  // Gene duplication should have been triggered for every gene
  for (const auto &gene_mutations : mutations) {
    EXPECT_TRUE(gene_mutations.gene_mutation.has_value());

    auto gene_mutation = gene_mutations.gene_mutation;
    EXPECT_EQ(*gene_mutation, MutationType::GeneDuplication);
  }

  // Confirm that gene duplication works correctly by applying a single gene
  // duplication mutation (on the first gene in the genome)
  const Gene duplicated_gene = genome.chromosome[0];
  const std::size_t gene_id = genome.chromosome[0].id;
  std::size_t gene_n_occurences = 0;

  for (const auto &gene : genome.chromosome) {
    if (gene.id == gene_id) {
      gene_n_occurences += 1;
    }
  }

  // Single occurance of the gene _before_ duplicating
  EXPECT_EQ(gene_n_occurences, 1);

  const auto single_gene_dup = std::vector<GeneMutations>(mutations.begin(), mutations.begin() + 1);
  genome.apply_mutations(single_gene_dup, params, RNG);

  const std::size_t after_n_genes = genome.n_genes;
  const std::size_t after_n_tfbs = genome.n_tfbs;
  const std::size_t after_length = genome.length;

  // Ensure genome stats get updated correctly
  test_genome_statistics_correct(genome);

  EXPECT_EQ(initial_n_genes + 1, after_n_genes);
  EXPECT_EQ(initial_n_tfbs + duplicated_gene.tfbss.size(), after_n_tfbs);
  EXPECT_EQ(initial_length + 1 + duplicated_gene.tfbss.size(), after_length);

  std::size_t gene_n_occurences_after = 0;

  for (const auto &gene : genome.chromosome) {
    if (gene.id == gene_id) {
      gene_n_occurences_after += 1;

      // Ensure that the TFBSs are the same in all copies of the duplicated gene
      for (std::size_t i = 0; i < gene.tfbss.size(); i++) {
        EXPECT_EQ(gene.tfbss[i].gene_id, duplicated_gene.tfbss[i].gene_id);
        EXPECT_EQ(gene.tfbss[i].weight, duplicated_gene.tfbss[i].weight);
        EXPECT_EQ(gene.tfbss[i].binding_affinity, duplicated_gene.tfbss[i].binding_affinity);
        EXPECT_EQ(gene.tfbss[i].binding_affinity2, duplicated_gene.tfbss[i].binding_affinity2);
      }
    }
  }

  // Two occurances of the gene _after_ duplicating
  EXPECT_EQ(gene_n_occurences_after, 2);
}

TEST(LinearGenome, GeneDeletion) {
  Parameters params;
  set_probabilities_zero(params);
  params.prob_gene_deletion = 1.0;

  LinearGenome genome;
  genome.init_random(params, RNG);

  const std::size_t initial_n_genes = genome.n_genes;
  const std::size_t initial_n_tfbs = genome.n_tfbs;
  const std::size_t initial_length = genome.length;

  std::vector<GeneMutations> mutations = genome.generate_genome_mutations(params, RNG);

  // Gene deletion should have been triggered for every gene
  for (const auto &gene_mutations : mutations) {
    EXPECT_TRUE(gene_mutations.gene_mutation.has_value());

    auto gene_mutation = gene_mutations.gene_mutation;
    EXPECT_EQ(*gene_mutation, MutationType::GeneDeletion);
  }

  const Gene deleted_gene = genome.chromosome[0];

  // Confirm that the gene is deleted properly
  // First we manually slice off the first gene of the chromosome vector
  const auto manually_deleted_chromosome =
    std::vector<Gene>(genome.chromosome.begin() + 1, genome.chromosome.end());

  // Then we do it through the apply_mutations function
  const auto single_gene_del = std::vector<GeneMutations>(mutations.begin(), mutations.begin() + 1);
  genome.apply_mutations(single_gene_del, params, RNG);

  const std::size_t after_n_genes = genome.n_genes;
  const std::size_t after_n_tfbs = genome.n_tfbs;
  const std::size_t after_length = genome.length;

  // Ensure genome stats get updated correctly
  test_genome_statistics_correct(genome);

  EXPECT_EQ(initial_n_genes - 1, after_n_genes);
  EXPECT_EQ(initial_n_tfbs - deleted_gene.tfbss.size(), after_n_tfbs);
  EXPECT_EQ(initial_length - 1 - deleted_gene.tfbss.size(), after_length);

  // Ensure the genome is updated correctly
  for (std::size_t i = 0; i < genome.chromosome.size(); i++) {
    const auto &genome_gene = genome.chromosome[i];
    const auto &manual_gene = manually_deleted_chromosome[i];

    EXPECT_EQ(genome_gene.id, manual_gene.id);
  }
}

TEST(LinearGenome, GeneChangeMaxExpr) {
  Parameters params;
  set_probabilities_zero(params);
  params.prob_gene_max_expr_change = 1.0;

  LinearGenome genome;
  genome.init_random(params, RNG);

  std::vector<GeneMutations> mutations = genome.generate_genome_mutations(params, RNG);

  // Gene max expr change should have been triggered for every gene
  for (const auto &gene_mutations : mutations) {
    EXPECT_TRUE(gene_mutations.gene_mutation.has_value());

    auto gene_mutation = gene_mutations.gene_mutation;
    EXPECT_EQ(*gene_mutation, MutationType::GeneChangeMaxExpr);
  }

  const auto chromosome_before = genome.chromosome;

  // Here we apply all mutations as it's easy to check if the mutation was
  // successfully applied
  genome.apply_mutations(mutations, params, RNG);

  test_genome_statistics_correct(genome);

  // Ensure the max expr value changed
  for (std::size_t i = 0; i < genome.chromosome.size(); i++) {
    const auto &gene_after = genome.chromosome[i];
    const auto &gene_before = chromosome_before[i];

    EXPECT_NE(gene_before.max_expr, gene_after.max_expr);
  }
}

TEST(LinearGenome, GeneChangeDecayRate) {
  Parameters params;
  set_probabilities_zero(params);
  params.prob_gene_decay_change = 1.0;

  LinearGenome genome;
  genome.init_random(params, RNG);

  std::vector<GeneMutations> mutations = genome.generate_genome_mutations(params, RNG);

  // Gene decay rate change should have been triggered for every gene
  for (const auto &gene_mutations : mutations) {
    EXPECT_TRUE(gene_mutations.gene_mutation.has_value());

    auto gene_mutation = gene_mutations.gene_mutation;
    EXPECT_EQ(*gene_mutation, MutationType::GeneChangeDecayRate);
  }

  const auto chromosome_before = genome.chromosome;

  genome.apply_mutations(mutations, params, RNG);

  test_genome_statistics_correct(genome);

  // Ensure the decay rate changed
  for (std::size_t i = 0; i < genome.chromosome.size(); i++) {
    const auto &gene_after = genome.chromosome[i];
    const auto &gene_before = chromosome_before[i];

    EXPECT_NE(gene_before.decay_rate, gene_after.decay_rate);
  }
}

TEST(LinearGenome, TFBSReverseWeight) {
  Parameters params;
  set_probabilities_zero(params);
  params.prob_tfbs_weight_rev = 1.0;

  LinearGenome genome;
  genome.init_random(params, RNG);

  std::vector<GeneMutations> mutations = genome.generate_genome_mutations(params, RNG);

  // TFBS weight reverse should have been triggered for every TFBS
  for (const auto &gene_mutations : mutations) {
    for (const auto &tfbs_mutation : gene_mutations.tfbs_mutations) {
      EXPECT_TRUE(tfbs_mutation.has_value());

      EXPECT_EQ(*tfbs_mutation, MutationType::TFBSReverseWeight);
    }
  }

  const auto chromosome_before = genome.chromosome;

  genome.apply_mutations(mutations, params, RNG);

  test_genome_statistics_correct(genome);

  // Ensure the TFBS weights were flipped
  for (std::size_t i = 0; i < genome.chromosome.size(); i++) {
    const auto &gene_after = genome.chromosome[i];
    const auto &gene_before = chromosome_before[i];

    for (std::size_t j = 0; j < gene_after.tfbss.size(); j++) {
      const auto &tfbs_after = gene_after.tfbss[j];
      const auto &tfbs_before = gene_before.tfbss[j];

      EXPECT_EQ(tfbs_before.weight, -tfbs_after.weight);
    }
  }
}

TEST(LinearGenome, TFBSBindingAffinity) {
  Parameters params;
  set_probabilities_zero(params);
  params.prob_tfbs_binding_aff_change = 1.0;

  LinearGenome genome;
  genome.init_random(params, RNG);

  std::vector<GeneMutations> mutations = genome.generate_genome_mutations(params, RNG);

  // TFBS weight reverse should have been triggered for every TFBS
  for (const auto &gene_mutations : mutations) {
    for (const auto &tfbs_mutation : gene_mutations.tfbs_mutations) {
      EXPECT_TRUE(tfbs_mutation.has_value());

      EXPECT_EQ(*tfbs_mutation, MutationType::TFBSChangeBindingAffinity);
    }
  }

  const auto chromosome_before = genome.chromosome;

  genome.apply_mutations(mutations, params, RNG);

  test_genome_statistics_correct(genome);

  // Ensure the TFBS binding affinities were changed
  for (std::size_t i = 0; i < genome.chromosome.size(); i++) {
    const auto &gene_after = genome.chromosome[i];
    const auto &gene_before = chromosome_before[i];

    for (std::size_t j = 0; j < gene_after.tfbss.size(); j++) {
      const auto &tfbs_after = gene_after.tfbss[j];
      const auto &tfbs_before = gene_before.tfbss[j];

      EXPECT_NE(tfbs_before.binding_affinity, tfbs_after.binding_affinity);
      // Ensure its square is updated correctly
      EXPECT_EQ(tfbs_before.binding_affinity2, tfbs_before.binding_affinity * tfbs_before.binding_affinity);
      EXPECT_EQ(tfbs_after.binding_affinity2, tfbs_after.binding_affinity * tfbs_after.binding_affinity);
    }
  }
}

TEST(LinearGenome, TFBSDuplication) {
  Parameters params;
  set_probabilities_zero(params);
  params.prob_tfbs_duplication = 1.0;

  LinearGenome genome;
  genome.init_random(params, RNG);

  std::vector<GeneMutations> mutations = genome.generate_genome_mutations(params, RNG);

  // TFBS duplication should have been triggered for every TFBS
  for (const auto &gene_mutations : mutations) {
    for (const auto &tfbs_mutation : gene_mutations.tfbs_mutations) {
      EXPECT_TRUE(tfbs_mutation.has_value());

      EXPECT_EQ(*tfbs_mutation, MutationType::TFBSDuplication);
    }
  }

  const auto genome_before = genome;
  const auto chromosome_before = genome_before.chromosome;
  const auto duplicated_tfbs = genome.chromosome[0].tfbss[0];

  // Only apply the TFBS duplication occurring on the first TFBS of the first gene
  GeneMutations single_tfbs_dup(genome.chromosome[0].tfbss.size());
  single_tfbs_dup.tfbs_mutations[0] = mutations[0].tfbs_mutations[0];

  genome.apply_mutations(std::vector<GeneMutations>{single_tfbs_dup}, params, RNG);

  // Ensure genome stats get updated correctly
  test_genome_statistics_correct(genome);

  EXPECT_EQ(chromosome_before.size(), genome.chromosome.size());
  EXPECT_EQ(genome_before.n_genes, genome.n_genes);
  EXPECT_EQ(genome_before.n_tfbs + 1, genome.n_tfbs);

  // Ensure the TFBS is duplicated somewhere in the genome
  for (std::size_t i = 0; i < genome.chromosome.size(); i++) {
    const auto &gene_after = genome.chromosome[i];
    const auto &gene_before = chromosome_before[i];

    if (gene_after.tfbss.size() != gene_before.tfbss.size()) {
      // Change in number of TFBS in a gene indicates that this is the gene where
      // the TFBS was duplicated into
      const auto &tfbs_copy = gene_after.tfbss.back();

      EXPECT_EQ(tfbs_copy.binding_affinity2, duplicated_tfbs.binding_affinity2);
      EXPECT_EQ(tfbs_copy.binding_affinity, duplicated_tfbs.binding_affinity);
      EXPECT_EQ(tfbs_copy.gene_id, duplicated_tfbs.gene_id);
      EXPECT_EQ(tfbs_copy.weight, duplicated_tfbs.weight);
    }
  }
}

TEST(LinearGenome, WholeGenomeDuplication) {
  Parameters params;
  set_probabilities_zero(params);
  params.prob_whole_genome_duplication = 1.0;

  LinearGenome genome;
  genome.init_random(params, RNG);

  const auto genome_before = genome;

  genome.mutate(params, RNG);

  EXPECT_EQ(genome_before.chromosome.size() * 2, genome.chromosome.size());
  EXPECT_EQ(genome_before.n_genes * 2, genome.n_genes);
  EXPECT_EQ(genome_before.length * 2, genome.length);
  EXPECT_EQ(genome_before.n_tfbs * 2, genome.n_tfbs);

  // Assure the genes and TFBSs have been duplicated correctly
  for (std::size_t i = 0; i < genome_before.chromosome.size(); i++) {
    const std::size_t duplicated_i = genome_before.chromosome.size() + i;

    const auto &gene = genome.chromosome[i];
    const auto &duplicated_gene = genome.chromosome[duplicated_i];

    EXPECT_EQ(gene.id, duplicated_gene.id);
    EXPECT_EQ(gene.max_expr, duplicated_gene.max_expr);
    EXPECT_EQ(gene.tfbss.size(), duplicated_gene.tfbss.size());

    // Ensure that the TFBSs are the same in all copies of the duplicated gene
    for (std::size_t j = 0; j < gene.tfbss.size(); j++) {
      EXPECT_EQ(gene.tfbss[j].gene_id, duplicated_gene.tfbss[j].gene_id);
      EXPECT_EQ(gene.tfbss[j].weight, duplicated_gene.tfbss[j].weight);
      EXPECT_EQ(gene.tfbss[j].binding_affinity, duplicated_gene.tfbss[j].binding_affinity);
    }
  }
}

TEST(LinearGenome, PruneApplyAndUndo) {
  Parameters params;
  LinearGenome genome;
  genome.init_random(params, RNG);

  const auto genome_before = genome;

  std::vector<LinearGenome::Prune> prunes = genome.get_all_prunes();

  // Ensure that applying and undoing of prunes works
  for (const auto &prune : prunes) {
    genome.apply_prune(prune);

    EXPECT_NE(genome.length, genome_before.length);

    genome.undo_prune(prune);

    EXPECT_EQ(genome.length, genome_before.length);
  }

  // Ensure the genome is in the same state as before after undoing all prunes
  for (std::size_t i = 0; i < genome_before.chromosome.size(); i++) {
    const auto &gene_before = genome_before.chromosome[i];
    const auto &gene_after = genome.chromosome[i];

    EXPECT_EQ(gene_before.id, gene_after.id);

    for (std::size_t j = 0; j < gene_before.tfbss.size(); j++) {
      const auto &tfbs_before = genome_before.chromosome[i].tfbss[j];
      const auto &tfbs_after = genome.chromosome[i].tfbss[j];

      EXPECT_EQ(tfbs_before.gene_id, tfbs_after.gene_id);
    }
  }
}

TEST(LinearGenome, Prune) {
  Parameters params;
  LinearGenome genome;
  genome.init_random(params, RNG);

  const auto genome_before = genome;
}

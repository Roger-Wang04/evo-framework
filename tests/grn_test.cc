#include "evo/genotypes/linear_genome.hh"
#include "evo/genotypes/grn.hh"

#include <gtest/gtest.h>

TEST(GRN, LinearGenomeGRNMap) {
  // Create sample genome
  std::vector<Gene> chromosome = {
    Gene(0, 25.0, 25.0, {
      TFBS(0, 1.0, 5.0)
    }),
    Gene(0, 25.0, 25.0, {
      TFBS(0, -1.0, 5.0),
      TFBS(2, -1.0, 5.0)
    }),
    Gene(1, 25.0, 25.0, {
      TFBS(2, 1.0, 5.0)
    }),
    Gene(2, 25.0, 25.0, {
      TFBS(1, 1.0, 5.0),
      TFBS(0, 1.0, 5.0)
    }),
  };
  LinearGenome genome(chromosome);

  GRN grn;
  grn.from_genome(genome);

  EXPECT_EQ(chromosome.size(), grn.vertices.size());
  EXPECT_EQ(chromosome.size(), grn.edges.size());

  // First gene (id 0)
  EXPECT_EQ(grn.vertices[0].gene_id, 0);
  EXPECT_EQ(grn.edges[0].size(), 2);

  // First TFBS
  EXPECT_EQ(grn.edges[0][0].vertex_from.gene_id, 0);
  EXPECT_EQ(grn.edges[0][0].weight, 1.0);

  // Second TFBS
  EXPECT_EQ(grn.edges[0][1].vertex_from.gene_id, 0);
  EXPECT_EQ(grn.edges[0][1].weight, 1.0);

  // Second gene (id 0)
  EXPECT_EQ(grn.vertices[1].gene_id, 0);
  EXPECT_EQ(grn.edges[1].size(), 3);

  // First TFBS
  EXPECT_EQ(grn.edges[1][0].vertex_from.gene_id, 0);
  EXPECT_EQ(grn.edges[1][0].weight, -1.0);

  // Second TFBS
  EXPECT_EQ(grn.edges[1][1].vertex_from.gene_id, 0);
  EXPECT_EQ(grn.edges[1][1].weight, -1.0);

  // Third TFBS
  EXPECT_EQ(grn.edges[1][2].vertex_from.gene_id, 2);
  EXPECT_EQ(grn.edges[1][2].weight, -1.0);

  // Third gene (id 1)
  EXPECT_EQ(grn.vertices[2].gene_id, 1);
  EXPECT_EQ(grn.edges[2].size(), 1);

  // First TFBS
  EXPECT_EQ(grn.edges[2][0].vertex_from.gene_id, 2);
  EXPECT_EQ(grn.edges[2][0].weight, 1.0);

  // Fourth gene (id 2)
  EXPECT_EQ(grn.vertices[3].gene_id, 2);
  EXPECT_EQ(grn.edges[3].size(), 3);

  // First TFBS
  EXPECT_EQ(grn.edges[3][0].vertex_from.gene_id, 1);
  EXPECT_EQ(grn.edges[3][0].weight, 1.0);

  EXPECT_EQ(grn.edges[3][1].vertex_from.gene_id, 0);
  EXPECT_EQ(grn.edges[3][1].weight, 1.0);

  EXPECT_EQ(grn.edges[3][2].vertex_from.gene_id, 0);
  EXPECT_EQ(grn.edges[3][2].weight, 1.0);
}

TEST(GRN, PruneUnusedVertices) {
  Parameters params;

  params.phenotype_gene_ids = {7};
  params.morphogen_gene_ids = {8};

  // Create sample genome
  std::vector<Gene> chromosome = {
    Gene(0, 25.0, 25.0, {
      TFBS(0, 1.0, 5.0),
      TFBS(1, -1.0, 5.0),
      TFBS(8, 1.0, 5.0),
    }),
    Gene(0, 25.0, 25.0, {
      TFBS(0, -1.0, 5.0),
      TFBS(2, -1.0, 5.0)
    }),
    Gene(1, 25.0, 25.0, {
      TFBS(2, 1.0, 5.0),
      TFBS(5, 1.0, 5.0)
    }),
    Gene(2, 25.0, 25.0, {
      TFBS(1, 1.0, 5.0),
      TFBS(0, 1.0, 5.0),
      TFBS(5, 1.0, 5.0),
    }),
    // Gene 3 has no incoming _and_ outgoing edges, so it should be pruned
    Gene(3, 25.0, 25.0, {}),
    // Gene 4 has only incoming edges, so it should be pruned
    Gene(4, 25.0, 25.0, {
      TFBS(0, 1.0, 5.0),
      TFBS(1, 1.0, 5.0),
      TFBS(2, 1.0, 5.0),
      TFBS(3, 1.0, 5.0)
    }),
    // Gene 5 has only outgoing edges, so it should be pruned
    Gene(5, 25.0, 25.0, {}),
    // Gene 6 has only a self-loop, so it should be pruned
    Gene(6, 25.0, 25.0, {
      TFBS(6, 1.0, 5.0),
    }),
    // Gene 7 has no outgoing edges, but it's a phenotype gene so it shouldn't be
    // pruned
    Gene(7, 25.0, 25.0, {
      TFBS(0, 1.0, 5.0)
    }),
    // Gene 8 has no incoming edges, but it's a morphogen gene so it shouldn't be
    // pruned
    Gene(8, 25.0, 25.0, {}),
  };
  LinearGenome genome(chromosome);

  GRN grn;
  grn.from_genome(genome);

  EXPECT_EQ(grn.vertices.size(), chromosome.size());
  EXPECT_EQ(grn.edges.size(), chromosome.size());

  grn.prune_unused_vertices(params);

  EXPECT_EQ(grn.vertices.size(), 6);
  EXPECT_EQ(grn.edges.size(), 6);

  for (const auto &v : grn.vertices) {
    // Genes 3, 4, 5, and 6 should have been removed
    EXPECT_NE(v.gene_id, 3);
    EXPECT_NE(v.gene_id, 4);
    EXPECT_NE(v.gene_id, 5);
    EXPECT_NE(v.gene_id, 6);
  }

  // Ensure that morphogen and phenotype genes aren't removed
  const auto &gene_7 = std::find_if(grn.vertices.begin(), grn.vertices.end(), [](const auto &v) {
    return v.gene_id == 7;
  });
  EXPECT_NE(gene_7, grn.vertices.end());

  const auto &gene_8 = std::find_if(grn.vertices.begin(), grn.vertices.end(), [](const auto &v) {
    return v.gene_id == 8;
  });
  EXPECT_NE(gene_8, grn.vertices.end());
}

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

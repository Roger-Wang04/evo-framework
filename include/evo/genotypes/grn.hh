#pragma once

#include <cstddef>
#include <thirdparty/json.hpp>
#include <unordered_map>
#include <vector>

#include "evo/genotypes/linear_genome.hh"

struct Vertex {
  std::size_t label;
  std::size_t gene_id;
  double max_expr;
  double decay_rate;
};

// Serialization
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(Vertex, label, gene_id, max_expr, decay_rate)

struct Edge {
  double weight;
  double binding_affinity;
  double binding_affinity2;
  Vertex vertex_from;
  bool in_use;
};

// Serialization
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(Edge, weight, binding_affinity, vertex_from,
                                   in_use)

class GRN {
 public:
  std::vector<Vertex> vertices;
  std::vector<std::vector<Edge>> edges;

  GRN() {}
  void from_genome(const LinearGenome &genome);
  void prune_unused_vertices(const Parameters &params);

 private:
  std::unordered_map<std::size_t, std::size_t> vertex_in_degrees;
  std::unordered_map<std::size_t, std::size_t> gene_id_out_degrees;
};

// Serialization
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(GRN, vertices, edges)

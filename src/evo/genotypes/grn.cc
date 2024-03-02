#include "evo/genotypes/grn.hh"
#include "evo/genotypes/linear_genome.hh"

/**
 * @brief Map a linear genome to a GRN
 *
 * @param genome Linear genome
 */
void GRN::from_genome(const LinearGenome &genome) {
  static const std::size_t EDGE_RESERVE_SIZE = 10;

  const std::size_t n_genes = genome.chromosome.size();

  this->vertices.reserve(n_genes);
  this->edges.reserve(n_genes);

  // Create vertex (gene) list
  for (std::size_t i = 0; i < n_genes; i++) {
    const auto &gene = genome.chromosome[i];

    Vertex gene_vertex = {.label = i,
                          .gene_id = gene.id,
                          .max_expr = gene.max_expr,
                          .decay_rate = gene.decay_rate};

    this->vertices.push_back(gene_vertex);

    this->vertex_in_degrees[i] = 0;
    this->gene_id_out_degrees[gene.id] = 0;
  }

  // Create incoming edge list for each vertex (gene)
  for (std::size_t i = 0; i < n_genes; i++) {
    const auto &gene = genome.chromosome[i];

    std::vector<Edge> edges;
    edges.reserve(EDGE_RESERVE_SIZE);

    for (const auto &tfbs : gene.tfbss) {
      bool first = true;

      // Create an outgoing edge from each gene with the gene type of the TFBS
      // to the gene the TFBS belongs to
      for (const auto &v : this->vertices) {
        if (v.gene_id != tfbs.gene_id) {
          continue;
        }

        Edge new_edge = {
            .weight = tfbs.weight,
            .binding_affinity = tfbs.binding_affinity,
            .binding_affinity2 = tfbs.binding_affinity2,
            .vertex_from = v,
            .in_use = true,
        };

        if (first) {
          first = false;
        } else {
          new_edge.in_use = false;
        }

        edges.push_back(new_edge);

        this->gene_id_out_degrees[v.gene_id] += 1;

        if (gene.id != v.gene_id) {
          // Don't count self-loops towards in degree for pruning
          this->vertex_in_degrees[i] += 1;
        }
      }
    }

    this->edges.push_back(edges);
  }
}

void GRN::prune_unused_vertices(const Parameters &params) {
  std::vector<std::size_t> vertex_idxs_to_remove;
  vertex_idxs_to_remove.reserve(this->vertices.size());

  for (std::size_t vertex_i = 0; vertex_i < this->vertices.size(); vertex_i++) {
    const auto &vertex = this->vertices[vertex_i];
    const auto &vertex_in_degree = this->vertex_in_degrees[vertex_i];
    const auto &vertex_out_degree = this->gene_id_out_degrees[vertex.gene_id];

    const bool remove_vertex =
        (vertex_in_degree == 0 &&
         !params.morphogen_gene_ids.contains(vertex.gene_id)) ||
        (vertex_out_degree == 0 &&
         !params.phenotype_gene_ids.contains(vertex.gene_id));

    if (remove_vertex) {
      vertex_idxs_to_remove.push_back(vertex_i);
    }
  }

  // Iterate in reverse so we can remove indices without the indices changing
  for (auto it = vertex_idxs_to_remove.rbegin();
       it != vertex_idxs_to_remove.rend(); ++it) {
    std::size_t idx = *it;
    this->vertices.erase(this->vertices.begin() + idx);
    this->edges.erase(this->edges.begin() + idx);
  }
  // Also remove non-used edges
  for (std::size_t vertex_i = 0; vertex_i < this->vertices.size(); vertex_i++) {
    this->edges[vertex_i].erase(
        std::remove_if(this->edges[vertex_i].begin(),
                       this->edges[vertex_i].end(),
                       [](const auto &e) { return !e.in_use; }),
        this->edges[vertex_i].end());
  }
}

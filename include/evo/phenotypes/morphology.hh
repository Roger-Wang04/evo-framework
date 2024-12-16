#pragma once

#include <cstddef>
#include <fstream>
#include <thirdparty/Eigen/Eigen>
#include <thirdparty/json.hpp>
#include <vector>

#include "evo/parameters.hh"

namespace fs = std::filesystem;
using json = nlohmann::json;

using SparseMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor>;

struct Cell {
  std::size_t id;
  double area;
  double circumference{0.0};
  double x;
  double y;
  int is_constitutive;
  double mult;
  std::vector<std::size_t> neighbour_ids;
  std::vector<double> neighbour_interactions;
  std::vector<std::tuple<double, double>> edges;
};

// Serialization
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE(Cell,

                                   id, area, x, y, is_constitutive, mult,
                                   neighbour_ids, neighbour_interactions, edges)

struct CellInteraction {
  std::size_t cell_id;
  double interaction_strength;
};

class Morphology {
 public:
  std::size_t id;
  std::vector<Cell> cells;
  // Neighbour map where indices are cell ids and the values are the list of
  // neighbours for that cell id
  std::vector<std::vector<CellInteraction>> interaction_list;
  // Diffusion matrix
  std::vector<SparseMatrix> diffusion_laplacians;

  Morphology() = default;
  Morphology(const fs::path &morphology_file, std::size_t id,
             const Parameters &params, const std::vector<double> &diffusion_coeffs,
             std::size_t n_diffusion_laplacians)
      : Morphology(json::parse(std::ifstream(morphology_file)), id, params,
                   diffusion_coeffs, n_diffusion_laplacians) {}
  Morphology(const json &cells_json, std::size_t id, const Parameters &params,
             const std::vector<double> &diffusion_coeffs,
             std::size_t n_diffusion_laplacians = 1);

  void init_interaction_list();
  void init_diffusion_laplacians(std::size_t n_diffusion_laplacians,
                                 const std::vector<double> &diffusion_coeffs,
                                 const Parameters &params);
  void set_diffusion_coeffs(const std::vector<double> &diffusion_coeffs,
                            const Parameters &params);
  void determine_cell_circumferences();
};

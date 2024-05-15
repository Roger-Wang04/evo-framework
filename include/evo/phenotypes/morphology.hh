#pragma once

#include <cstddef>
#include <fstream>
#include <thirdparty/json.hpp>
#include <thirdparty/Eigen/Eigen>
#include <vector>

#include "evo/parameters.hh"

using json = nlohmann::json;

using SparseMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor>;

struct Cell {
  std::size_t id;
  double area;
  int is_constitutive;
  double mult;
  std::vector<std::size_t> neighbour_ids;
  std::vector<double> neighbour_interactions;
};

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
  Morphology(const Parameters &params,
             const std::vector<double> &diffusion_coeffs,
             std::size_t n_diffusion_laplacians = 1);

  void init_1d_tissue(const Parameters &params);
  void init_interaction_list();
  void init_diffusion_laplacians(std::size_t n_diffusion_laplacians,
                                 const std::vector<double> &diffusion_coeffs,
                                 const Parameters &params);
  void set_diffusion_coeffs(const std::vector<double> &diffusion_coeffs,
                            const Parameters &params);
};

#include "evo/phenotypes/petal/morphology.hh"
#include <iostream>

/**
 * @brief Create a morphology from a file. This initialisation should be done once
 * in the `pre_run` function of a phenotype to prevent reading from disk every time
 * a morphology is needed.
 *
 * @param morphology_file Path to the morphology file
 * @param id Morphology id
 * @param params Parameters
 * @param diffusion_coeffs List of diffusion coefficients for each diffusion Laplacian
 * @param n_diffusion_laplacians Number of unique diffusion Laplacians
 */
Morphology::Morphology(
  fs::path morphology_file,
  std::size_t id,
  const Parameters &params,
  const std::vector<double> &diffusion_coeffs,
  std::size_t n_diffusion_laplacians
) {
  this->id = id;

  // Load cells from path
  std::ifstream in_file(morphology_file);
  this->cells = json::parse(in_file);

  if (this->cells.size() != params.n_dev_cells) {
    LOG_S(ERROR) << "Mismatch between parameters cell numbers (" << params.n_dev_cells <<
      ") and loaded morphology file (" << this->cells.size() << ")";
    exit(1);
  }

  // Determine interaction list (what cells interact and with what strength)
  this->init_interaction_list();

  // Initialise cell interaction matrices (diffusion and signalling)
  this->init_diffusion_laplacians(n_diffusion_laplacians, diffusion_coeffs, params);
  this->init_signalling_matrix(params);
}

void Morphology::init_interaction_list() {
  this->interaction_list.reserve(this->cells.size());

  // This loop assumes that the cells are ordered in the morphology files.
  for (const auto &cell: this->cells) {
    std::vector<CellInteraction> interactions;
    interactions.reserve(cell.neighbour_ids.size());

    std::transform(
      cell.neighbour_ids.begin(),
      cell.neighbour_ids.end(),
      cell.neighbour_interactions.begin(),
      std::back_inserter(interactions),
      [](const std::size_t &cell_id, const double &interaction_strength) {
        return CellInteraction{
          .cell_id = cell_id,
          .interaction_strength = interaction_strength
        };
      }
    );

    this->interaction_list.push_back(interactions);
  }
}

void Morphology::init_diffusion_laplacians(
  std::size_t n_diffusion_laplacians,
  const std::vector<double> &diffusion_coeffs,
  const Parameters &params
) {
  if (diffusion_coeffs.size() != n_diffusion_laplacians) {
    LOG_S(ERROR) << "Mismatch between number of diffusion coeffs requested (" << n_diffusion_laplacians <<
      ") and number of coeffs provided (" << diffusion_coeffs.size() << ")";
    exit(1);
  }

  this->diffusion_laplacians.clear();
  this->diffusion_laplacians.reserve(n_diffusion_laplacians);

  // Initialize the diffusion Laplacians as correctly sized identity matrices
  for (std::size_t i = 0; i < n_diffusion_laplacians; i++) {
    sparse_matrix laplacian;

    laplacian.resize(params.n_dev_cells, params.n_dev_cells);
    // 7 = estimated number of non-zero enties per column
    laplacian.reserve(Eigen::VectorXi::Constant(params.n_dev_cells, 7));

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      laplacian.insert(n, n) = 1;
    }

    this->diffusion_laplacians.push_back(laplacian);
  }

  // Then insert the off-diagonal interaction entries
  this->set_diffusion_coeffs(diffusion_coeffs, params);
}

void Morphology::set_diffusion_coeffs(
  const std::vector<double> &diffusion_coeffs,
  const Parameters &params
) {
  for (std::size_t i = 0; i < diffusion_coeffs.size(); i++) {
    auto &laplacian = this->diffusion_laplacians[i];
    const double &diff_coeff = diffusion_coeffs[i];

    double D;
    double Dc;
    double Dnb;

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      const auto &interaction_list = this->interaction_list[n];

      for (const auto &nb : interaction_list) {
        if (nb.cell_id > n) {
          D = diff_coeff * params.dt * nb.interaction_strength;
          Dc = D / this->cells[n].area;
          Dnb = D / this->cells[nb.cell_id].area;

          laplacian.insert(n, nb.cell_id) = -Dc;
          laplacian.insert(nb.cell_id, n) = -Dnb;
          laplacian.coeffRef(n, n) += Dc;
          laplacian.coeffRef(nb.cell_id, nb.cell_id) += Dnb;
        }
      }
    }

    laplacian.makeCompressed();
  }
}

void Morphology::init_signalling_matrix(const Parameters &params) {
  this->signalling_matrix.resize(params.n_dev_cells, params.n_dev_cells);
  // 7 = estimated number of non-zero enties per column
  this->signalling_matrix.reserve(Eigen::VectorXi::Constant(params.n_dev_cells, 7));

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    const auto &interaction_list = this->interaction_list[n];

    for (const auto &nb : interaction_list) {
      if (nb.cell_id > n) {
        this->signalling_matrix.insert(n, nb.cell_id) = nb.interaction_strength;
        this->signalling_matrix.insert(nb.cell_id, n) = nb.interaction_strength;
      }
    }
  }

  this->signalling_matrix.makeCompressed();
}

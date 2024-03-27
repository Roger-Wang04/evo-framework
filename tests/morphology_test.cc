#include "evo/phenotypes/morphology.hh"

#include <gtest/gtest.h>
#include <thirdparty/json.hpp>

using json = nlohmann::json;

const json CELLS_EXAMPLE = json::parse(R"(
[
  {
    "id": 0,
    "area": 10.1282018180858,
    "x": 8.46251601682961,
    "y": 19.4293906247602,
    "is_constitutive": 1,
    "mult": 1,
    "neighbour_ids": [4],
    "neighbour_interactions": [4.53860222753903],
    "edges": [[11.1021625976499, 18.5669282008401], [7.87704351014598, 21.7602833410085], [7.87704351014598, 21.7602833410085], [5.44342729462369, 19.8916794170749], [5.44342729462369, 19.8916794170749], [6.22688297991941, 18.5669282008401], [6.22688297991941, 18.5669282008401], [11.1021625976499, 18.5669282008401]]
  },
  {
    "id": 1,
    "area": 7.72816062441427,
    "x": 72.7487060939313,
    "y": 19.634695879918,
    "is_constitutive": 1,
    "mult": 1,
    "neighbour_ids": [2, 3],
    "neighbour_interactions": [0.113312374079957, 3.57662758890121],
    "edges": [[75.0687806247789, 20.7622624534408], [72.8120259765482, 21.5581780158428], [72.8120259765482, 21.5581780158428], [70.6892910570478, 18.6795913190031], [70.6892910570478, 18.6795913190031], [70.6771784221005, 18.5669282008399], [70.6771784221005, 18.5669282008399], [73.7731170200804, 18.5669282008398], [73.7731170200804, 18.5669282008398], [75.0522672017544, 20.7298530359311], [75.0522672017544, 20.7298530359311], [75.0687806247789, 20.7622624534408]]
  },
  {
    "id": 2,
    "area": 8.90473191161016,
    "x": 68.8799644964131,
    "y": 20.0506319505691,
    "is_constitutive": 0,
    "mult": 0,
    "neighbour_ids": [1, 3],
    "neighbour_interactions": [0.113312374079957, 3.04397902430903],
    "edges": [[70.6892910570477, 18.6795913190031], [69.5206319111076, 21.4902930287268], [69.5206319111076, 21.4902930287268], [68.0675327907968, 22.0217634820921], [68.0675327907968, 22.0217634820921], [66.7836451567852, 19.2778720847354], [66.7836451567852, 19.2778720847354], [67.2812972049508, 18.5669282008399], [67.2812972049508, 18.5669282008399], [70.6771784221005, 18.5669282008399], [70.6771784221005, 18.5669282008399], [70.6892910570478, 18.6795913190031]]
  },
  {
    "id": 3,
    "area": 6.52347330844054,
    "x": 70.993159695851,
    "y": 20.9292754894534,
    "is_constitutive": 0,
    "mult": 0,
    "neighbour_ids": [1, 2],
    "neighbour_interactions": [3.57662758890121, 3.04397902430903],
    "edges": [[72.8120259765482, 21.5581780158428], [72.1901128950478, 22.4125125440762], [72.1901128950478, 22.4125125440762], [71.637367354265, 22.5445840585177], [71.637367354265, 22.5445840585177], [69.5206319111076, 21.4902930287268], [69.5206319111076, 21.4902930287268], [70.6892910570477, 18.6795913190031], [70.6892910570478, 18.6795913190031], [72.8120259765482, 21.5581780158428]]
  },
  {
    "id": 4,
    "area": 16.2026730382762,
    "x": 10.2136167253465,
    "y": 21.1979093366757,
    "is_constitutive": 0,
    "mult": 0,
    "neighbour_ids": [0],
    "neighbour_interactions": [4.53860222753903],
    "edges": [[9.91390516472261, 23.7312526355116], [8.07024266091515, 22.2558609268874], [8.07024266091515, 22.2558609268874], [7.87704351014598, 21.7602833410085], [7.87704351014598, 21.7602833410085], [11.1021625976499, 18.5669282008401], [11.1021625976499, 18.5669282008401], [12.7187027950493, 18.5669282008401], [12.7187027950493, 18.5669282008401], [13.8890419557122, 20.1796399871118], [13.8890419557122, 20.1796399871118], [9.91390516472261, 23.7312526355116]]
  }
]
)");

TEST(Morphology, InteractionAndLaplacianCorrect) {
  Parameters params;
  params.n_dev_cells = CELLS_EXAMPLE.size();

  const auto morphology = Morphology(
    CELLS_EXAMPLE,
    0,
    params,
    {params.diffusion_coeff},
    1
  );

  // Ensure the cells are loaded correctly from JSON
  std::size_t i = 0;
  for (const auto &morph_cell : morphology.cells) {
    const auto &json_cell = CELLS_EXAMPLE[i];

    EXPECT_EQ(morph_cell.id, json_cell["id"]);
    EXPECT_EQ(morph_cell.area, json_cell["area"]);
    EXPECT_EQ(morph_cell.x, json_cell["x"]);
    EXPECT_EQ(morph_cell.y, json_cell["y"]);
    EXPECT_EQ(morph_cell.is_constitutive, json_cell["is_constitutive"]);
    EXPECT_EQ(morph_cell.mult, json_cell["mult"]);

    std::size_t j = 0;
    for (const auto neigh_id : morph_cell.neighbour_ids) {
      const auto json_neigh_id = json_cell["neighbour_ids"][j];

      EXPECT_EQ(neigh_id, json_neigh_id);
      j++;
    }

    i++;
  }

  // Ensure the interaction list is correct
  i = 0;
  for (const auto &cell_interactions : morphology.interaction_list) {
    const auto &json_cell = CELLS_EXAMPLE[i];

    std::size_t j = 0;
    for (const auto &interaction : cell_interactions) {
      EXPECT_EQ(interaction.cell_id, json_cell["neighbour_ids"][j]);
      EXPECT_EQ(interaction.interaction_strength, json_cell["neighbour_interactions"][j]);
      j++;
    }

    i++;
  }

  // Cell 0 and 4 interactions
  // row 0, col 0 = 1 + (dt)*D*w_{0,4}/A_0
  const double J_0_4 = params.dt*params.diffusion_coeff*(double)CELLS_EXAMPLE[0]["neighbour_interactions"][0];
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(0, 0),
    1 + J_0_4/(double)CELLS_EXAMPLE[0]["area"]
  );

  // row 0, col 4 = -(dt)*D*w_{0,4}/A_0
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(0, 4),
    -J_0_4/(double)CELLS_EXAMPLE[0]["area"]
  );

  // row 4, col 0 = -(dt)*D*w_{0,4}/A_4
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(4, 0),
    -J_0_4/(double)CELLS_EXAMPLE[4]["area"]
  );

  // row 4, col 4 = 1 + (dt)*D*w_{0,4}/A_4
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(4, 4),
    1 + J_0_4/(double)CELLS_EXAMPLE[4]["area"]
  );

  // Cell 1 diagonal
  // row 1, col 1 = 1 + (dt)*D*w_{1,2}/A_1 + (dt)*D*w_{1,3}/A_1
  const double J_1_2 = params.dt*params.diffusion_coeff*(double)CELLS_EXAMPLE[1]["neighbour_interactions"][0];
  const double J_1_3 = params.dt*params.diffusion_coeff*(double)CELLS_EXAMPLE[1]["neighbour_interactions"][1];
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(1, 1),
    1 + J_1_2/(double)CELLS_EXAMPLE[1]["area"] + J_1_3/(double)CELLS_EXAMPLE[1]["area"]
  );

  // Cell 1 and 2 interactions
  // row 1, col 2 = -(dt)*D*w_{1,2}/A_1
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(1, 2),
    -J_1_2/(double)CELLS_EXAMPLE[1]["area"]
  );

  // row 2, col 1 = -(dt)*D*w_{1,2}/A_2
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(2, 1),
    -J_1_2/(double)CELLS_EXAMPLE[2]["area"]
  );

  // Cell 1 and 3 interactions
  // row 1, col 3 = -(dt)*D*w_{1,3}/A_1
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(1, 3),
    -J_1_3/(double)CELLS_EXAMPLE[1]["area"]
  );

  // row 3, col 1 = -(dt)*D*w_{1,3}/A_3
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(3, 1),
    -J_1_3/(double)CELLS_EXAMPLE[3]["area"]
  );

  // Cell 2 diagonal
  // row 2, col 2 = 1 + (dt)*D*w_{2,1}/A_2 + (dt)*D*w_{2,3}/A_2
  const double J_2_3 = params.dt*params.diffusion_coeff*(double)CELLS_EXAMPLE[2]["neighbour_interactions"][1];
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(2, 2),
    1 + J_1_2/(double)CELLS_EXAMPLE[2]["area"] + J_2_3/(double)CELLS_EXAMPLE[2]["area"]
  );

  // Cell 2 and 3 interactions
  // row 2, col 3 = -(dt)*D*w_{2,3}/A_2
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(2, 3),
    -J_2_3/(double)CELLS_EXAMPLE[2]["area"]
  );

  // row 3, col 2 = -(dt)*D*w_{2,3}/A_3
  EXPECT_EQ(
    morphology.diffusion_laplacians[0].coeff(3, 2),
    -J_2_3/(double)CELLS_EXAMPLE[3]["area"]
  );
}

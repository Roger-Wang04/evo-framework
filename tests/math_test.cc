#include "evo/math.hh"

#include <gtest/gtest.h>

const static double dt = 0.1;
const static double dt_over_24 = dt/24.0;

TEST(Math, RungeKuttaBirthDeath) {
  // Compare our RK4 birth-death function against precomputed values
  EXPECT_EQ(
    math::rk4_birth_death(10.0, 5.0, 3.0, dt, dt_over_24),
    -2.1596875
  );
  EXPECT_EQ(
    math::rk4_birth_death(0.0, 0.0, 3.0, dt, dt_over_24),
    0.0
  );

  // Constant death_rate version
  double dd = dt * 3.0;
  double dd_prod = dt_over_24 * (dd * (dd * (dd - 4) + 12) - 24);
  EXPECT_EQ(
    math::rk4_birth_death(10.0, 5.0, 3.0, dt, dt_over_24),
    math::rk4_birth_death_dd(10.0, 5.0, 3.0, dd_prod)
  );

  EXPECT_EQ(
    math::rk4_birth_death(0.0, 0.0, 0.0001, dt, dt_over_24),
    math::rk4_birth_death_dd(0.0, 0.0, 0.0001, dd_prod)
  );
}

TEST(Math, RungeKuttaHeteroDimer) {
  double k_on = 0.01;
  double k_off = 0.005;

  // Compare our RK4 heterodimerisation function against precomputed values
  EXPECT_LT(
    std::abs(math::rk4_hetero_dimer(100.0, 20.0, 0.0, k_on, k_off, dt) - -1.8853794996491047),
    1e-12
  );
  EXPECT_LT(
    std::abs(math::rk4_hetero_dimer(0.0, 10.0, 800.0, k_on, k_off, dt) - 0.3978545615669023),
    1e-12
  );
}

TEST(Math, RungeKuttaHomoDimer) {
  double k_on = 0.001;
  double k_off = 0.005;

  // Compare our RK4 homodimerisation function against precomputed values
  EXPECT_LT(
    std::abs(math::rk4_homo_dimer(0.0, 10.0, k_on, k_off, dt) - -0.004998746876642602),
    1e-12
  );

  EXPECT_LT(
    std::abs(math::rk4_homo_dimer(500.0, 0.5, k_on, k_off, dt) - 22.72146503986495),
    1e-12
  );

  EXPECT_LT(
    std::abs(math::rk4_homo_dimer(100.0, 120, k_on, k_off, dt) - 0.9213325476285998),
    1e-12
  );
}

TEST(Math, RungeKuttaPigment) {
  const double K_Hp = 200.0;
  const double KM_pigment = 200.0;
  const double k_pigment = 50.0;
  const double dt = 0.2;
  const double prig_birth = 10.0;
  const double dig_birth = 20.0;
  const double protein_death_rate = 0.2;

  const double prig = 400.0;
  const double dig = 300.0;
  const double S = 200.0;

  auto dpigment = math::rk4_pigment(
    prig,
    dig,
    S,
    K_Hp,
    KM_pigment,
    k_pigment,
    prig_birth,
    dig_birth,
    protein_death_rate,
    dt
  );

  // Compare our RK4 pigment function against precomputed values
  std::array<double, 5> expected = {
    -13.723695999999999,
    -7.842112,
    4.0918858886763845,
    4.633623989060719,
    -8.725509877737105
  };

  for (std::size_t i = 0; i < dpigment.size(); i++) {
    EXPECT_LT(
      std::abs(dpigment[i] - expected[i]),
      1e-12
    ) << i;
  }
}

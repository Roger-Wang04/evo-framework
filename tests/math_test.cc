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

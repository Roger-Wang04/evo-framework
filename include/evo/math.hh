#pragma once

#include <immintrin.h>

namespace math {
/**
 * @brief Hill function with n = 2. This function assumes the squares of the inputs
 * are given.
 *
 * @param x2 Concentration squared
 * @param h2 Dissociation constant squared
 * @return TFBS activity
 */
inline double hill2(double x2, double h2) {
  return x2 / (x2 + h2);
}

const double ONE_OVER_SIX = 1.0 / 6.0;

/**
 * @brief RK4 method for a simple birth-death process where only the death
 * involves the state variable. This shows up for mRNA transcription and
 * mRNA -> protein translation in GRN-based phenotypes.
 *
 * @param x State variable (unit C)
 * @param birth Birth (unit C/t)
 * @param death_rate Death rate (unit 1/t)
 * @param dt Step size
 * @param dt_half dt/2.0
 * @param dt_over_six dt/6.0
 * @return Change in x during dt
 */
inline double rk4_birth_death(
  double x,
  double birth,
  double death_rate,
  double dt,
  double dt_half,
  double dt_over_six
) {
  double k1 = (birth - death_rate * x);
  double k2 = (birth - death_rate * (x + dt_half * k1));
  double k3 = (birth - death_rate * (x + dt_half * k2));
  double k4 = (birth - death_rate * (x + dt * k3));
  return dt_over_six * ((k1 + k4) + 2.0 * (k2 + k3));
}

const __m256d halfs = _mm256_set1_pd(0.5);
const __m256d twos = _mm256_set1_pd(2.0);
const __m256d one_over_six = _mm256_set1_pd(1.0/6.0);

inline __m256d rk4_birth_death_avx2(__m256d state, __m256d births, __m256d deaths, __m256d dts) {
  __m256d k1_1 = _mm256_fnmadd_pd(deaths, state, births); // birth - (death_rate * x)
  __m256d k1 = _mm256_mul_pd(dts, k1_1); // dt * (birth - (death_rate * x))

  __m256d k2_1 = _mm256_fmadd_pd(halfs, k1, state); // x + (0.5 * k1)
  __m256d k2_2 = _mm256_fnmadd_pd(deaths, k2_1, births); // birth - death_rate * (x + (0.5 * k1))
  __m256d k2 = _mm256_mul_pd(k2_2, dts); // dt * (birth - (death_rate * (x + (0.5 * k1))))

  __m256d k3_1 = _mm256_fmadd_pd(halfs, k2, state); // x + (0.5 * k2)
  __m256d k3_2 = _mm256_fnmadd_pd(deaths, k3_1, births); // birth - death_rate * (x + (0.5 * k2))
  __m256d k3 = _mm256_mul_pd(k3_2, dts); // dt * (birth - (death_rate * (x + (0.5 * k2))))
                                         //
  __m256d k4_1 = _mm256_add_pd(state, k3); // x + k3
  __m256d k4_2 = _mm256_fnmadd_pd(deaths, k4_1, births); // birth - death_rate * (x + (0.5 * k3))
  __m256d k4 = _mm256_mul_pd(dts, k4_2); // dt * (births - (death_rate * (x + k3)))

  __m256d ret_1 = _mm256_add_pd(k2, k3); // k2 + k3
  __m256d ret_2 = _mm256_fmadd_pd(twos, ret_1, k1); // k1 + (2.0 * (k2 + k3))
  __m256d ret_3 = _mm256_add_pd(ret_2, k4); // k4 + k1 + (2.0 * (k2 + k3))
  __m256d ret = _mm256_mul_pd(one_over_six, ret_3); // 1/6 * (k4 + k1 + (2.0 * (k2 + k3)))

  return ret;
}
} // namespace math

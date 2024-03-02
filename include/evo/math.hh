#pragma once

namespace math {
/**
 * @brief Hill function with n = 2. This function assumes the squares of the
 * inputs are given.
 *
 * @param x2 Concentration squared
 * @param h2 Dissociation constant squared
 * @return TFBS activity
 */
inline double hill2(double x2, double h2) { return x2 / (x2 + h2); }

/**
 * @brief RK4 method for a simple birth-death process where only the death
 * involves the state variable. This shows up for mRNA transcription and
 * mRNA -> protein translation in GRN-based phenotypes.
 *
 * Note that this function is a heavily optimized (only 6 instructions!) version
 * of the RK4 method for the birth-death process of the form dx/dt = b - δx. It
 * is a polynomial rewritten in Horner form to minimize the number of FLOPs.
 *
 * @param x State variable (unit C)
 * @param birth Birth (unit C/t)
 * @param death_rate Death rate (unit 1/t)
 * @param dt Step size
 * @param dt_over_24 dt/24.0
 * @return Change in x during dt
 */
inline double rk4_birth_death(double x, double birth, double death_rate,
                              double dt, double dt_over_24) {
  double dd = dt * death_rate;
  return dt_over_24 * (death_rate * x - birth) *
         (dd * (dd * (dd - 4) + 12) - 24);
}

/**
 * @brief Equivalent of rk4_birth_death, but when `death_rate` is constant (such
 * is the case in protein decay), the expression `dt_over_24*(dd*(dd*(dd - 4) +
 * 12) - 24)` becomes constant and we can save FLOPs by evaluating it only once
 * and passing it as `dd_prod`.
 *
 * @param x State variable (unit C)
 * @param birth Birth (unit C/t)
 * @param death_rate Death rate (unit 1/t)
 * @param dt_over_24 dt/24.0
 * @param dd_prod Constant equivalent to dt_over_24*(dd*(dd(dd - 4) + 12) - 24)
 * above
 * @return Change in x during dt
 */
inline double rk4_birth_death_dd(double x, double birth, double death_rate,
                                 double dd_prod) {
  return (death_rate * x - birth) * dd_prod;
}
}  // namespace math

#include "evo/math.hh"

namespace math {
/**
 * @brief Hill function with n = 2. This function assumes the squares of the inputs
 * are given.
 *
 * @param x2 Concentration squared
 * @param h2 Dissociation constant squared
 * @return TFBS activity
 */
double hill2(double x2, double h2) {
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
 * @return Change in x during dt
 */
double rk4_birth_death(double x, double birth, double death_rate, double dt) {
    double k1 = (birth - death_rate * x) * dt;
    double k2 = (birth - death_rate * (x + 0.5 * k1)) * dt;
    double k3 = (birth - death_rate * (x + 0.5 * k2)) * dt;
    double k4 = (birth - death_rate * (x + k3)) * dt;
    return ONE_OVER_SIX * (k1 + 2.0 * (k2 + k3) + k4);
}
} // namespace math

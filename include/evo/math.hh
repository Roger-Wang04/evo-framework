#pragma once

#include <array>
#include <cmath>

namespace math {
/**
 * @brief Hill function. If a Hill coefficient different than n = 1 is desired,
 * the arguments should be passed as x^n and k^n with the desired n.
 *
 * @param x Concentration
 * @param k Dissociation constant
 * @return Fraction of the protein bound by ligand x
 */
inline double hill(double x, double k) { return x / (x + k); }
}  // namespace math

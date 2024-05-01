#pragma once

#include <array>
#include <cmath>
#include "thirdparty/vectorclass/vectormath_exp.h"
#include "thirdparty/vectorclass/vectormath_trig.h"

#include "evo/rng.hh"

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

const rng::Xoshiro256PlusPlus::simd_double_type TWOPI(2.0 * M_PI);
const rng::Xoshiro256PlusPlus::simd_double_type MINUSTWOS(-2.0);

/**
 * @brief Use the Box–Muller transform to generate 8 normally distributed
 * random numbers from 8 uniformly  (0, 1) distributed random numbers.
 * Note that the new, normally distributed, random numbers are written to the
 * uniform random number registers passed as arguments, overwriting the uniform
 * random numbers.
 *
 * @param rands1 First SIMD register of uniform random numbers in (0, 1)
 * @param rands2 Second SIMD register of uniform random numbers in (0, 1)
 * @param std Standard deviation of normal distribution (mean = 0 is assumed)
 */
template <class T>
inline void generate_wiener_random(T &rands1, T &rands2, const T std) {
  const T radius = std * sqrt(MINUSTWOS * log(rands1));
  const T theta = TWOPI * rands2;
  T costheta;
  const T sintheta = sincos(&costheta, theta);

  rands1 = radius * costheta;
  rands2 = radius * sintheta;
}
}  // namespace math

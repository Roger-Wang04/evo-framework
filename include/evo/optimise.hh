#pragma once

#include <cmath>
#include <functional>

namespace optimise {
template <class T>
int sign(const T val) {
  return (T(0) < val) - (val < T(0));
}

const double SQRT_EPS = std::sqrt(std::numeric_limits<double>::epsilon());
const double GOLDEN_MEAN = 0.5 * (3.0 - std::sqrt(5.0));

constexpr double DEFAULT_TOLERANCE = 1e-3;
constexpr std::size_t DEFAULT_MAX_ITER = 100;

/**
 * @brief Implementation of Brent's algorithm to perform bounded minimization.
 * Implementation taken from scipy (see
 * https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize_scalar.html)
 *
 * @tparam T Type of parameter to optimise
 * @param fun Function to optimise
 * @param lower_bound Lower bound of scalar parameter
 * @param upper_bound Upper bound of scalar parameter
 * @param xatol Absolute error in solution
 * @param max_iter Maximum number of iterations
 * @return Optimized `x` parameter that minimizes the function
 */
template <class T>
inline T minimise_scalar_bounded(const std::function<T(T)> &fun, double lower_bound,
                                 double upper_bound,
                                 doublet xatol = DEFAULT_TOLERANCE,
                                 std::size_t max_iter = DEFAULT_MAX_ITER) {
  double a = lower_bound;
  double b = upper_bound;
  double fulc = a + GOLDEN_MEAN * (b - a);
  double nfc = fulc;
  double xf = fulc;
  double rat = 0.0;
  double e = 0.0;

  double x = xf;
  double fx = fun(x);
  std::size_t num = 1;
  double fu = std::numeric_limits<double>::infinity();

  double ffulc = fx;
  double fnfc = fx;
  double xm = 0.5 * (a + b);
  double tol1 = SQRT_EPS * std::abs(xf) + xatol / 3.0;
  double tol2 = 2.0 * tol1;

  while (std::abs(xf - xm) > (tol2 - 0.5 * (b - a))) {
    std::size_t golden = 1;

    if (std::abs(e) > tol1) {
      golden = 0;
      double r = (xf - nfc) * (fx - ffulc);
      double q = (xf - fulc) * (fx - fnfc);
      double p = (xf - fulc) * q - (xf - nfc) * r;
      q = 2.0 * (q - r);

      if (q > 0.0) {
        p = -p;
      }

      q = std::abs(q);
      r = e;
      e = rat;

      if ((std::abs(p) < std::abs(0.5 * q * r)) && (p > q * (a - xf)) &&
          (p < q * (b - xf))) {
        rat = (p + 0.0) / q;
        x = xf + rat;

        if (((x - a) < tol2) || ((b - x) < tol2)) {
          double si = sign(xm - xf) + ((xm - xf) == 0);
          rat = tol1 * si;
        }
      } else {
        golden = 1;
      }
    }

    if (golden) {
      if (xf > xm) {
        e = a - xf;
      } else {
        e = b - xf;
      }

      rat = GOLDEN_MEAN * e;
    }

    double si = sign(rat) + (rat == 0);
    x = xf + si * std::max(std::abs(rat), tol1);
    fu = fun(x);
    num += 1;

    if (fu <= fx) {
      if (x >= xf) {
        a = xf;
      } else {
        b = xf;
      }

      fulc = nfc;
      ffulc = fnfc;
      nfc = xf;
      fnfc = fx;
      xf = x;
      fx = fu;
    } else {
      if (x < xf) {
        a = x;
      } else {
        b = x;
      }

      if ((fu <= fnfc) || (nfc == xf)) {
        fulc = nfc;
        ffulc = fnfc;
        nfc = x;
        fnfc = fu;
      } else if ((fu <= ffulc) || (fulc == xf) || (fulc == nfc)) {
        fulc = x;
        ffulc = fu;
      }
    }

    xm = 0.5 * (a + b);
    tol1 = SQRT_EPS * std::abs(xf) + xatol / 3.0;
    tol2 = 2.0 * tol1;

    if (num > max_iter) {
      break;
    }
  }

  return xf;
}
}  // namespace optimise

#pragma once

#include <array>
#include <cmath>

namespace math {

// Dimer RK functions
double hetero_f(double a, double b, double ab, double k_on, double k_off);
double homo_f(double a, double aa, double k_on, double k_off);

// Pigment RK functions
double dprotein_dt(double dig, double birth, double death_rate);
double substrate_mm(double S, double KM_pigment);
double da_dt(double prig, double substr, double K_Hp);
double df_dt(double dig, double substr, double K_Hp);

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
         (dd * (dd * (dd - 4.0) + 12.0) - 24.0);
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

/**
 * @brief RK4 method for heterodimerisation.
 *
 * This function is a version of the RK4 method for the dimer kinetics of
 * the reaction A + B <-> AB with the following equations:
 *
 *     d[A]/dt  = -k_on*[A]*[B] + k_off*[AB].
 *     d[B]/dt  = d[A]/dt
 *     d[AB]/dt = -d[A]/dt
 *
 * Note that this function returns the change in [A] during dt, but the change
 * in [B] is the same, and the change in [AB] is just the negative of the change
 * in [A]. So, in turn, all changes in concentration (change in [A], [B], and
 * [AB]) can be retrieved from this function.
 *
 * @param a Concentration of protein A (unit C)
 * @param b Concentration of protein B (unit C)
 * @param ab Concentration of dimer AB (unit C)
 * @param k_on Association rate (unit 1/(Ct))
 * @param k_off Dissociation rate (unit 1/t)
 * @param dt Step size
 * @return Change in a during dt
 */
inline double rk4_hetero_dimer(double a, double b, double ab, double k_on,
                               double k_off, double dt) {
  // TODO: we might be able to reduce some of the error here (as it is quite
  // stiff) by using Ralston's fourth-order Runge-Kutta method, which uses
  // slightly more FLOPs but has minimum truncation error
  const double k1 = hetero_f(a, b, ab, k_on, k_off);

  const double dt_half = dt / 2.0;
  const double dt_half_k1 = dt_half * k1;

  // NOTE: d[A]/dt = d[B]/dt, and d[AB]/dt = -d[A]/dt. Hence, we only compute
  // and track these k's for d[A]/dt, and compute the change in B and AB from
  // there.
  const double k2 =
      hetero_f(a + dt_half_k1, b + dt_half_k1, ab - dt_half_k1, k_on, k_off);

  const double dt_half_k2 = dt_half * k2;
  const double k3 =
      hetero_f(a + dt_half_k2, b + dt_half_k2, ab - dt_half_k2, k_on, k_off);

  const double dt_k3 = dt * k3;
  const double k4 = hetero_f(a + dt_k3, b + dt_k3, ab - dt_k3, k_on, k_off);

  double da_dt = dt / 6.0 * (k1 + k4 + 2.0 * (k2 + k3));

  return da_dt;
}

inline double hetero_f(double a, double b, double ab, double k_on,
                       double k_off) {
  return k_off * ab - k_on * a * b;
}

/**
 * @brief RK4 method for homodimerisation.
 *
 * This function is a version of the RK4 method for the dimer kinetics of
 * the reaction A + A <-> AA with the following equations:
 *
 *     d[AA]/dt = -k_off*[AA] + k_on*[A]^2
 *     d[A]/dt  = 2*(k_off*[AA] - k_on*[A]^2)
 *              = -2*d[AA]/dt
 *
 * Note that this function returns the change in [AA] during dt, but the change
 * in [A] is just -2 times the change in [AA] (see above equations). Again,
 * both the change in [A] and [AA] can be retrieved from this function.
 *
 * @param a Concentration of protein A (unit C)
 * @param aa Concentration of dimer AA (unit C)
 * @param k_on Association rate (unit 1/(Ct))
 * @param k_off Dissociation rate (unit 1/t)
 * @param dt Step size
 * @return Change in a during dt
 */
inline double rk4_homo_dimer(double a, double aa, double k_on, double k_off,
                             double dt) {
  const double k1 = homo_f(a, aa, k_on, k_off);

  const double dt_half = dt / 2.0;

  // NOTE: d[A]/dt = -2*d[AA]/dt, hence we only compute and track the k's for
  // d[AA]/dt and computer the A value from there. Note that the first argument
  // to `homo_f` is equal to `a - 2.0 * dt/2.0 * k1`.
  const double k2 = homo_f(a - dt * k1, aa + dt_half * k1, k_on, k_off);
  const double k3 = homo_f(a - dt * k2, aa + dt_half * k2, k_on, k_off);
  const double k4 = homo_f(a - dt * 2.0 * k3, aa + dt * k3, k_on, k_off);

  double daa_dt = dt / 6.0 * (k1 + k4 + 2.0 * (k2 + k3));

  return daa_dt;
}

inline double homo_f(double a, double aa, double k_on, double k_off) {
  return k_on * a * a - k_off * aa;
}

constexpr double ONE_OVER_SIX = 1.0/6.0;

/**
 * @brief RK4 method for pigment enzyme kinetics.
 *
 * This function is a version of the RK4 method for the pigment kinetics of
 * anthocyanin (a) and flavonol (F). It numerically integrates the following
 * system:
 *
 *     da/dt = PRIG**4/(PRIG**4 + K_Hp**4) * S/(S + KM_pigment) * k_pigment
 *     dF/dt = DIG**4/(DIG**4 + K_Hp**4) * S/(S + KM_pigment) * k_pigment
 *     dS/dt = -(da/dt + dF/dt)
 *
 * It returns
 * in [A] is just -2 times the change in [AA] (see above equations). Again,
 * both the change in [A] and [AA] can be retrieved from this function.
 *
 * @param prig PRIG concentration (unit C)
 * @param dig DIG concentration (unit C)
 * @param S Substrate concentration (unit C)
 * @param K_Hp Dissociation constant (unit C)
 * @param KM_pigment Substrate-enzyme dissociation constant (unit C)
 * @param k_pigment
 * @param prig_birth
 * @param dig_birth
 * @param protein_death_rate
 * @param dt Step size
 * @return Changes in PRIG, DIG, a, F, and S during dt
 */
inline std::array<double, 5> rk4_pigment(double prig, double dig, double S,
                                         double K_Hp, double KM_pigment,
                                         double k_pigment, double prig_birth,
                                         double dig_birth,
                                         double protein_death_rate, double dt) {
  double K_Hp4 = std::pow(K_Hp, 4);

  double k1_substr = substrate_mm(S, KM_pigment) * k_pigment;

  double k1[4] = {
    dt * dprotein_dt(prig, prig_birth, protein_death_rate), // dprig/dt
    dt * dprotein_dt(dig, dig_birth, protein_death_rate),   // ddig/dt
    dt * df_dt(dig, k1_substr, K_Hp4),                      // df/dt
    dt * da_dt(prig, k1_substr, K_Hp4)                      // da/dt
  };

  double k2_substr = substrate_mm(S + 0.5 * -(k1[2] + k1[3]), KM_pigment) * k_pigment;

  double k2[4] = {
    dt * dprotein_dt(prig + 0.5 * k1[0], prig_birth, protein_death_rate),
    dt * dprotein_dt(dig + 0.5 * k1[1], dig_birth, protein_death_rate),
    dt * df_dt(dig + 0.5 * k1[1], k2_substr, K_Hp4),
    dt * da_dt(prig + 0.5 * k1[0], k2_substr, K_Hp4)
  };

  double k3_substr = substrate_mm(S + 0.5 * -(k2[2] + k2[3]), KM_pigment) * k_pigment;

  double k3[4] = {
    dt * dprotein_dt(prig + 0.5 * k2[0], prig_birth, protein_death_rate),
    dt * dprotein_dt(dig + 0.5 * k2[1], dig_birth, protein_death_rate),
    dt * df_dt(dig + 0.5 * k2[1], k3_substr, K_Hp4),
    dt * da_dt(prig + 0.5 * k2[0], k3_substr, K_Hp4)
  };

  double k4_substr = substrate_mm(S + -(k3[2] + k3[3]), KM_pigment) * k_pigment;

  double k4[4] = {
    dt * dprotein_dt(prig + k3[0], prig_birth, protein_death_rate),
    dt * dprotein_dt(dig + k3[1], dig_birth, protein_death_rate),
    dt * df_dt(dig + k3[1], k4_substr, K_Hp4),
    dt * da_dt(prig + k3[0], k4_substr, K_Hp4)
  };

  std::array<double, 5> result;
  for (int i = 0; i < 4; ++i) {
    result[i] = ONE_OVER_SIX * (k1[i] + k4[i] + 2.0 * (k2[i] + k3[i]));
  }

  const double k1_S = -(k1[2] + k1[3]);
  const double k2_S = -(k2[2] + k2[3]);
  const double k3_S = -(k3[2] + k3[3]);
  const double k4_S = -(k4[2] + k4[3]);
  result[4] = ONE_OVER_SIX * (k1_S + k4_S + 2.0 * (k2_S + k3_S));

  return result;
}

inline double dprotein_dt(double protein, double birth, double death_rate) {
  return birth - death_rate * protein;
}

inline double substrate_mm(double S, double KM_pigment) {
  return S / (S + KM_pigment);
}

inline double da_dt(double prig, double substr, double K_Hp4) {
  double prig4 = std::pow(prig, 4);
  return (prig4 / (prig4 + K_Hp4)) * substr;
}

inline double df_dt(double dig, double substr, double K_Hp4) {
  double dig4 = std::pow(dig, 4);
  return (dig4 / (dig4 + K_Hp4)) * substr;
}
}  // namespace math

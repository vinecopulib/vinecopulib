// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/archimedean.hpp>
#include <vinecopulib/bicop/autodiff.hpp>

namespace vinecopulib {
//! @brief The BB7 copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class Bb7Bicop : public AutodiffBicop<Bb7Bicop, ArchimedeanBicop>
{
public:
  // constructor
  Bb7Bicop();

private:
  // density and h-function, for their values and derivatives
  friend class AutodiffBicop<Bb7Bicop, ArchimedeanBicop>;

  // With l_i = log(1 - u_i), p_i = (1 - u_i)^theta and b_i = -log(1 - p_i)
  // (the Joe generator), the generator is exp(delta b) - 1 and
  // C = 1 - (1 - e^(-x))^(1/theta) with x = log(e^(delta b_1) +
  // e^(delta b_2) - 1) / delta. Let m be the side with the larger b and n the
  // other, D = b_m - b_n and R = e^(-delta D) (1 - e^(-delta b_n)) / delta;
  // then x = b_m + rho with rho = R log1prel(delta R), smooth through
  // delta = 0 (where BB7 is Joe). With E = expm1(rho),
  // e = e^x - 1 = (p_m + E) / (1 - p_m) and
  // mu = log1p(E (1 - p_m) / (p_m (1 + E))) = log1p(E / p_m) - rho,
  // h_1 = exp((1/theta - 1) mu - (1 + delta) rho), times
  // ((1 - u_1) / (1 - u_2))^(theta - 1) e^(-(1 + delta) D) where m = 2, and
  // c = (1 - u_n)^(theta - 1) theta exp(b_n - delta D - (1 + 2 delta) rho +
  // (1/theta - 1) mu) (1 + delta + (theta - 1) / (theta e)). Where the last
  // term dominates (near (1, 1) for theta > 1), its factor
  // 1 / e = (1 - u_m)^(-theta) e^(-b_m - rho - mu) is taken out instead.
  // Near u_i = 0 (p_i > e^(-1/20)), k_i = b_i + log(theta) is formed
  // directly: k_i and the density depend on theta only at order u_i.
  //! the terms of the density and h-function shared by `pdf_parts` and
  //! `hfunc1_parts`
  template<class T>
  struct Terms
  {
    T l1, l2, bn, kn, d, rho, em, pm, pe, am;
    bool m1, n_small;
  };

  template<class T>
  static Terms<T> terms(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T &theta = par[0], &delta = par[1];
    Terms<T> z;
    z.l1 = ad::log1p(-u1);
    z.l2 = ad::log1p(-u2);
    // p_i, 1 - p_i, b_i and, where u_i is small, k_i to full accuracy
    const std::array<const T*, 2> u = { &u1, &u2 }, l = { &z.l1, &z.l2 };
    std::array<T, 2> p{}, a{}, b{}, k{};
    std::array<bool, 2> small{};
    for (size_t i = 0; i < 2; ++i) {
      T lp = theta * *l[i];
      small[i] = ad::value(lp) > -0.05;
      if (small[i]) {
        T w = -*l[i] * ad::exprel(lp); // (1 - p) / theta
        a[i] = theta * w;
        p[i] = 1.0 - a[i];
        k[i] = -ad::log(w);
      } else if (ad::value(lp) > -0.6931471805599453) {
        a[i] = -ad::expm1(lp);
        p[i] = 1.0 - a[i];
        b[i] = -ad::log(a[i]);
      } else {
        // as (1 - u) (1 - u)^(theta - 1), exact in u for theta = 1
        p[i] = (1.0 - *u[i]) * ad::exp((theta - 1.0) * *l[i]);
        a[i] = 1.0 - p[i];
        b[i] = -ad::log1p(-p[i]);
      }
    }
    if (small[0] || small[1]) {
      T lt = ad::log(theta);
      for (size_t i = 0; i < 2; ++i) {
        if (small[i]) {
          b[i] = k[i] - lt;
        }
      }
    }
    z.m1 = ad::value(b[0]) >= ad::value(b[1]);
    z.n_small = z.m1 ? small[1] : small[0];
    z.bn = z.m1 ? b[1] : b[0];
    z.kn = z.m1 ? k[1] : k[0];
    T bm = z.m1 ? b[0] : b[1], km = z.m1 ? k[0] : k[1];
    T pm = z.m1 ? p[0] : p[1];
    z.am = z.m1 ? a[0] : a[1];
    z.d = (small[0] && small[1]) ? km - z.kn : bm - z.bn;
    T y = -delta * z.bn, ed = ad::exp(-delta * z.d);
    T r = -ed * ad::expm1(y); // delta R
    z.rho = (ad::value(y) > -0.05) ? ed * z.bn * ad::exprel(y) * ad::log1prel(r)
                                   : ad::log1p(r) / delta;
    z.em = ad::expm1(z.rho);
    z.pm = pm;
    z.pe = pm + z.em;
    return z;
  }

  //! mu = log1p(E (1 - p_m) / (p_m (1 + E)))
  template<class T>
  static T mu(const Terms<T>& z)
  {
    return tools_autodiff::log1p(z.em * z.am / (z.pm * (1.0 + z.em)));
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T &theta = par[0], &delta = par[1];
    auto z = terms(u1, u2, par);
    const T& ln = z.m1 ? z.l2 : z.l1;
    // s / t = (theta - 1) / (theta (1 + delta) e), with e = pe / am
    T s = (theta - 1.0) * z.am, t = theta * (1.0 + delta) * z.pe;
    if (ad::value(s) <= ad::value(t)) {
      // the factor theta goes into the exponent where k_n is formed
      T l = (theta - 1.0) * ln - delta * z.d - (1.0 + 2.0 * delta) * z.rho +
            (1.0 / theta - 1.0) * mu(z);
      if (z.n_small) {
        return { l + z.kn, 1.0 + delta + s / (theta * z.pe) };
      }
      return { l + z.bn, theta * (1.0 + delta) + s / z.pe };
    }
    const T& lm = z.m1 ? z.l1 : z.l2;
    return { (theta - 1.0) * ln - theta * lm - (1.0 + delta) * z.d -
               2.0 * (1.0 + delta) * z.rho + (1.0 / theta - 2.0) * mu(z) +
               ad::log(theta - 1.0),
             1.0 + t / s };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    const T &theta = par[0], &delta = par[1];
    auto z = terms(u1, u2, par);
    T lh = (1.0 / theta - 1.0) * mu(z) - (1.0 + delta) * z.rho;
    T l2 = (theta - 1.0) * (z.l1 - z.l2) - (1.0 + delta) * z.d;
    return { z.m1 ? lh : lh + l2, T(1.0) };
  }

  // C = 1 - (1 - e^(-x))^(1/theta) with e^(-x) = a_m e^(-rho) and
  // 1 - e^(-x) = e^(-rho) (p_m + E)
  template<class T>
  static std::array<T, 2> cdf_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    auto z = terms(u1, u2, par);
    T e = z.am * ad::exp(-z.rho);
    T l = (ad::value(e) < 0.5) ? ad::log1p(-e) : ad::log(z.pe) - z.rho;
    return { T(0.0), -ad::expm1(l / par[0]) };
  }

  // link between Kendall's tau and the par_bicop parameter
  double parameters_to_tau(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd parameters_to_taildep(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd tau_to_parameters(const double& tau) override;

  Eigen::MatrixXd get_start_parameters(const double tau) override;

  std::vector<std::pair<BicopFamily, Eigen::VectorXd>> get_nested_families()
    const override;
};
}

#include <vinecopulib/bicop/implementation/bb7.ipp>

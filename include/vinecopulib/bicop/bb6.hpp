// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/archimedean.hpp>
#include <vinecopulib/bicop/autodiff.hpp>

namespace vinecopulib {
//! @brief The BB6 copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class Bb6Bicop : public AutodiffBicop<Bb6Bicop, ArchimedeanBicop>
{
public:
  // constructor
  Bb6Bicop();

private:
  // density and h-function, for their values and derivatives
  friend class AutodiffBicop<Bb6Bicop, ArchimedeanBicop>;
  static constexpr int num_parameters = 2;

  // BB6 is the Gumbel copula with parameter delta in the coordinates
  // 1 - (1 - u_i)^theta. With l_i = log(1 - u_i), x = -log(1 - e^(theta l_1)),
  // y likewise, s = (x^delta + y^delta)^(1/delta), m = 1 - e^(-s) and the
  // Gumbel terms of (x, y) (r = min / max, P = log(s / max), B = x + y - s),
  // c = e^((theta - 1) (l_1 + l_2) + B) m^(1/theta - 2) r^(delta - 1)
  //     e^(-2 (delta - 1) P) (theta - 1 + m + theta (delta - 1) m / s) and
  // h_1 = e^((theta - 1) l_1 + x - s) m^(1/theta - 1) (x / s)^(delta - 1)
  // and C = 1 - m^(1/theta).
  // log m is carried relative to theta l_n, n the index of max(x, y), so that
  // it cancels (theta - 1) l_n analytically near (1, 1).
  //! the terms of the density and h-function shared by `pdf_parts` and
  //! `hfunc1_parts`
  template<class T>
  struct Terms
  {
    T l1, l2, x, y, lr, P, am, B, m, lm, lmr, mrel;
    bool x_max;
  };

  //! `{x, log(x / e^la), e^(-x)}` for x = -log(1 - e^la) and la < 0
  template<class T>
  static std::array<T, 3> gen(const T& la)
  {
    namespace ad = tools_autodiff;
    if (ad::value(la) < -0.6931471805599453) {
      T a = ad::exp(la);
      T k = ad::log1prel(-a); // x / a
      return { a * k, ad::log(k), 1.0 - a };
    }
    T p = -ad::expm1(la);
    T x = -ad::log(p);
    return { x, ad::log(x) - la, p };
  }

  template<class T>
  static Terms<T> terms(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T &theta = par[0], &delta = par[1];
    Terms<T> z;
    z.l1 = ad::log1p(-u1);
    z.l2 = ad::log1p(-u2);
    T la1 = theta * z.l1, la2 = theta * z.l2;
    auto g1 = gen(la1), g2 = gen(la2);
    z.x = g1[0];
    z.y = g2[0];
    const T &x = z.x, &y = z.y;

    // Gumbel terms of (x, y), with m = max(x, y) and s = m e^P
    z.x_max = ad::value(x) >= ad::value(y);
    const T &m = z.x_max ? x : y, &sm = z.x_max ? y : x;
    const T &la = z.x_max ? la1 : la2, &lk = z.x_max ? g1[1] : g2[1];
    const T& pm = z.x_max ? g1[2] : g2[2]; // e^(-m)
    z.lr = z.x_max ? theta * (z.l2 - z.l1) + (g2[1] - g1[1])
                   : theta * (z.l1 - z.l2) + (g1[1] - g2[1]);
    T dl = delta - 1.0;
    if (ad::value(dl) * ad::value(z.lr) > ad::value(delta) - 2.0) {
      T r = sm / m;
      T l1r = ad::log1p(r);
      T q = r * ad::expm1(dl * z.lr) / (1.0 + r);
      T d = (dl * l1r - ad::log1p(q)) / delta;
      z.B = -(x + y) * ad::expm1(-d);
      z.P = l1r - d;
      z.am = sm - z.B;
    } else {
      z.P = ad::log1p(ad::exp(delta * z.lr)) / delta;
      z.am = m * ad::expm1(z.P);
      z.B = sm - z.am;
    }

    // m, log m, log(m / e^la) and m / s
    T s = m + z.am;
    if (ad::value(s) < 0.6931471805599453) {
      z.mrel = ad::exprel(-s);
      z.m = s * z.mrel;
      z.lmr = lk + z.P + ad::log(z.mrel);
      z.lm = la + z.lmr;
    } else {
      T e = pm * ad::exp(-z.am);
      z.m = 1.0 - e;
      z.lm = ad::log1p(-e);
      z.lmr = z.lm - la;
      z.mrel = z.m / s;
    }
    return z;
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T &theta = par[0], &delta = par[1];
    auto z = terms(u1, u2, par);
    const T &ln = z.x_max ? z.l1 : z.l2, &lo = z.x_max ? z.l2 : z.l1;
    T l = (theta - 1.0) * (lo - ln) - ln + (1.0 / theta - 2.0) * z.lmr + z.B +
          (delta - 1.0) * (z.lr - 2.0 * z.P);
    // theta - 1 + m + theta (delta - 1) m / s, scaled by its larger term
    T w = (theta - 1.0) + theta * (delta - 1.0) * z.mrel;
    if (ad::value(w) <= ad::value(z.m)) {
      return { l + z.lm, 1.0 + w / z.m };
    }
    return { l + ad::log(w), 1.0 + z.m / w };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    const T &theta = par[0], &delta = par[1];
    auto z = terms(u1, u2, par);
    T l = (1.0 / theta - 1.0) * z.lmr;
    if (z.x_max) {
      return { l - z.am - (delta - 1.0) * z.P, T(1.0) };
    }
    return { l + (theta - 1.0) * (z.l1 - z.l2) + z.x - z.y - z.am +
               (delta - 1.0) * (z.lr - z.P),
             T(1.0) };
  }

  template<class T>
  static std::array<T, 2> cdf_parts(const T& u1, const T& u2, const T* par)
  {
    auto z = terms(u1, u2, par);
    return { T(0.0), -tools_autodiff::expm1(z.lm / par[0]) };
  }

  // link between Kendall's tau and the par_bicop parameter
  double parameters_to_tau(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd parameters_to_taildep(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd tau_to_parameters(const double& tau) override;

  Eigen::MatrixXd get_start_parameters(const double tau) override;
};
}

#include <vinecopulib/bicop/implementation/bb6.ipp>

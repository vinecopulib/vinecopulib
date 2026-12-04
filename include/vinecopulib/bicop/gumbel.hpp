// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/archimedean.hpp>
#include <vinecopulib/bicop/autodiff.hpp>

namespace vinecopulib {
//! @brief The Gumbel copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class GumbelBicop : public AutodiffBicop<GumbelBicop, ArchimedeanBicop>
{
public:
  // constructor
  GumbelBicop();

private:
  // generator, its inverse and derivatives for the archimedean copula
  double generator(
    const double& u,
    const Eigen::Ref<const Eigen::VectorXd>& parameters) override;

  double generator_inv(
    const double& u,
    const Eigen::Ref<const Eigen::VectorXd>& parameters) override;

  double generator_derivative(
    const double& u,
    const Eigen::Ref<const Eigen::VectorXd>& parameters) override;

  // density and h-function, for their values and derivatives
  friend class AutodiffBicop<GumbelBicop, ArchimedeanBicop>;

  // With x = -log(u1), y = -log(u2), m = max(x, y), s = min(x, y), r = s / m
  // and A = (x^theta + y^theta)^(1/theta) = m e^P, P = log1p(r^theta) / theta,
  // c = exp(B + (theta - 1)(log r - 2 P)) (1 + (theta - 1) / A) and
  // h_1 = exp(-(A - x) - (theta - 1) log(A / x)), where B = x + y - A and
  // am = A - m. Near independence (r^(theta - 1) > e^(theta - 2)) every term
  // carries a factor theta - 1.
  //! the terms of the density and h-function shared by `pdf_parts` and
  //! `hfunc1_parts`
  template<class T>
  struct Terms
  {
    T x, y, m, lr, P, am, B;
    bool x_max;
  };

  template<class T>
  static Terms<T> terms(const T& u1, const T& u2, const T& theta)
  {
    namespace ad = tools_autodiff;
    Terms<T> z;
    z.x = -ad::log(u1);
    z.y = -ad::log(u2);
    const T &x = z.x, &y = z.y;
    T lx = ad::log(x), ly = ad::log(y);
    z.x_max = ad::value(x) >= ad::value(y);
    z.m = z.x_max ? x : y;
    const T& s = z.x_max ? y : x;
    z.lr = z.x_max ? ly - lx : lx - ly; // log(s / m)
    T r = s / z.m;
    T dl = theta - 1.0;
    if (ad::value(dl) * ad::value(z.lr) > ad::value(theta) - 2.0) {
      T l1 = ad::log1p(r);
      T q = r * ad::expm1(dl * z.lr) / (1.0 + r);
      T d = (dl * l1 - ad::log1p(q)) / theta; // log(1 + r) - P >= 0
      z.B = -(x + y) * ad::expm1(-d);
      z.P = l1 - d;
      z.am = s - z.B;
    } else {
      z.P = ad::log1p(ad::exp(theta * z.lr)) / theta;
      z.am = z.m * ad::expm1(z.P);
      z.B = s - z.am;
    }
    return z;
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    const T& theta = par[0];
    auto z = terms(u1, u2, theta);
    return { z.B + (theta - 1.0) * (z.lr - 2.0 * z.P),
             1.0 + (theta - 1.0) / (z.m + z.am) };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T& theta = par[0];
    auto z = terms(u1, u2, theta);
    if (z.x_max) {
      return { -z.am - (theta - 1.0) * z.P, T(1.0) };
    }
    return { z.x - z.y - z.am - (theta - 1.0) * (z.P - z.lr), T(1.0) };
  }

  // inverse hfunction
  Eigen::VectorXd hinv1_raw(const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& parameters) override;

  // link between Kendall's tau and the par_bicop parameter
  Eigen::MatrixXd tau_to_parameters(const double& tau) override;

  double parameters_to_tau(const Eigen::MatrixXd& parameters) override;

  Eigen::MatrixXd parameters_to_taildep(
    const Eigen::MatrixXd& parameters) override;

  Eigen::VectorXd get_start_parameters(const double tau) override;
};
}

double
qcondgum(const double& q, const double& u, const double& de);

#include <vinecopulib/bicop/implementation/gumbel.ipp>

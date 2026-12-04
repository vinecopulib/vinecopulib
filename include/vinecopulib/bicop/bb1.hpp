// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <cmath>
#include <vinecopulib/bicop/archimedean.hpp>
#include <vinecopulib/bicop/autodiff.hpp>

namespace vinecopulib {

//! @brief The BB1 copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class Bb1Bicop : public AutodiffBicop<Bb1Bicop, ArchimedeanBicop>
{
public:
  // constructor
  Bb1Bicop();

private:
  // generator, its inverse and derivatives for the archimedean copula
  double generator(
    const double& u,
    const Eigen::Ref<const Eigen::VectorXd>& parameters) override;

  double generator_inv(
    const double& u,
    const Eigen::Ref<const Eigen::VectorXd>& parameters) override;

  Eigen::VectorXd cdf(const Eigen::MatrixXd& u,
                      const Eigen::MatrixXd& parameters) override;

  // density and h-function, for their values and derivatives
  friend class AutodiffBicop<Bb1Bicop, ArchimedeanBicop>;

  // With x_i = -log(u_i), a_i = (1 - u_i^theta) / theta and
  // y_i = a_i / u_i^theta, let m index the smaller u_i (the larger y_i) and s
  // the other one, rho = y_s / y_m = exp(lr), R = (1 + rho^delta)^(1/delta) =
  // exp(P), W = a_m (R - 1) and L = log1p(theta W) / theta. Then
  // C = u_m exp(-L), c = exp(x_s - theta (x_m - x_s) - (1 + 2 theta) L +
  // (delta - 1) (lr - 2 P)) (1 + theta delta + (delta - 1) u_m^theta / (a_m R))
  // and h_1 = exp(-(1 + theta) L - (delta - 1) P), times
  // exp(-(1 + theta) (x_m - x_s) + (delta - 1) lr) if m = 2. The terms are
  // bounded or of one sign, and a_i = x_i at theta = 0 (Gumbel). Near
  // delta = 1, where the u-derivatives of rho^delta lose a factor
  // delta / (delta - 1), R = (1 + rho) e^eta and W = sigma + (a_m + sigma)
  // expm1(eta) with sigma = a_m rho = a_s (u_m / u_s)^theta: log(rho), singular
  // where u_s tends to 1, then only enters through terms carrying a factor
  // delta - 1.
  //! the terms of the copula, density and h-function
  template<class T>
  struct Terms
  {
    T xm, xs, lr, P, L, R, b;
    bool m1;
  };

  template<class T>
  static Terms<T> terms(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T &theta = par[0], &delta = par[1];
    Terms<T> z;
    z.m1 = ad::value(u1) <= ad::value(u2);
    z.xm = -ad::log(z.m1 ? u1 : u2);
    z.xs = -ad::log(z.m1 ? u2 : u1);
    T tm = theta * z.xm, ts = theta * z.xs;
    T pm = ad::exp(-tm); // u_m^theta
    T am = (ad::value(tm) < 0.5) ? z.xm * ad::exprel(-tm) : (1.0 - pm) / theta;
    T w;
    if (ad::value(delta) < 1.01) {
      T ed = ad::exp(-theta * (z.xm - z.xs)); // (u_m / u_s)^theta
      T sigma = (ad::value(ts) < 0.5) ? z.xs * ad::exprel(-ts) * ed
                                      : (ed - pm) / theta; // a_m rho
      T rho = sigma / am;
      z.lr = ad::log(rho);
      T dm1 = delta - 1.0, l1 = ad::log1p(rho);
      T kappa = rho * ad::expm1(dm1 * z.lr) / (1.0 + rho);
      T eta = (ad::log1p(kappa) - dm1 * l1) / delta;
      T e = ad::expm1(eta);
      z.P = l1 + eta;
      z.R = (1.0 + rho) * (1.0 + e);
      w = sigma + (am + sigma) * e;
    } else {
      z.lr = ad::log(z.xs * ad::exprel(-ts) / am) - theta * (z.xm - z.xs);
      z.P = ad::log1p(ad::exp(delta * z.lr)) / delta;
      T rm1 = ad::expm1(z.P);
      z.R = 1.0 + rm1;
      w = am * rm1;
    }
    z.L = w * ad::log1prel(theta * w);
    z.b = pm / am;
    return z;
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    const T &theta = par[0], &delta = par[1];
    auto z = terms(u1, u2, par);
    return { z.xs - theta * (z.xm - z.xs) - (1.0 + 2.0 * theta) * z.L +
               (delta - 1.0) * (z.lr - 2.0 * z.P),
             1.0 + theta * delta + (delta - 1.0) * z.b / z.R };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    const T &theta = par[0], &delta = par[1];
    auto z = terms(u1, u2, par);
    if (z.m1) {
      return { -(1.0 + theta) * z.L - (delta - 1.0) * z.P, T(1.0) };
    }
    return { -(1.0 + theta) * (z.L + z.xm - z.xs) -
               (delta - 1.0) * (z.P - z.lr),
             T(1.0) };
  }

  // link between Kendall's tau and the par_bicop parameter
  double parameters_to_tau(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd parameters_to_taildep(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd tau_to_parameters(const double& tau) override;
};
}

#include <vinecopulib/bicop/implementation/bb1.ipp>

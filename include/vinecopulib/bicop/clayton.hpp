// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/archimedean.hpp>
#include <vinecopulib/bicop/autodiff.hpp>

namespace vinecopulib {
//! @brief The Clayton copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class ClaytonBicop : public AutodiffBicop<ClaytonBicop, ArchimedeanBicop>
{
public:
  // constructor
  ClaytonBicop();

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
  friend class AutodiffBicop<ClaytonBicop, ArchimedeanBicop>;

  // With x = -log(u1), y = -log(u2) and p = (1 - u1^theta)(1 - u2^theta),
  // G = y + log(1 - p) / theta = log(1 - u1^theta + (u1 / u2)^theta) / theta,
  // c = (1 + theta) exp(theta (y - x) + y - (1 + 2 theta) G) and
  // h_1 = exp(-(1 + theta) G). G is smooth through theta = 0 where p is small
  // and is formed in logs where p is not.
  template<class T>
  static T g(const T& x, const T& y, const T& theta)
  {
    namespace ad = tools_autodiff;
    T a = -ad::expm1(-theta * x);      // 1 - u1^theta
    T ye = y * ad::exprel(-theta * y); // (1 - u2^theta) / theta
    T p = theta * a * ye;
    if (ad::value(p) < 0.5) {
      return y - a * ye * ad::log1prel(-p);
    }
    return ad::log_add(a, theta * (y - x)) / theta;
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T& theta = par[0];
    T x = -ad::log(u1), y = -ad::log(u2);
    return { ad::log1p(theta) + theta * (y - x) + y -
               (1.0 + 2.0 * theta) * g(x, y, theta),
             T(1.0) };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T& theta = par[0];
    return { -(1.0 + theta) * g(-ad::log(u1), -ad::log(u2), theta), T(1.0) };
  }

  // inverse hfunction
  Eigen::VectorXd hinv1_raw(const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& parameters) override;

  // link between Kendall's tau and the par_bicop parameter
  Eigen::MatrixXd tau_to_parameters(const double& tau) override;

  double parameters_to_tau(const Eigen::MatrixXd& parameters) override;

  Eigen::MatrixXd parameters_to_taildep(
    const Eigen::MatrixXd& parameters) override;

  Eigen::MatrixXd get_start_parameters(const double tau) override;
};
}

#include <vinecopulib/bicop/implementation/clayton.ipp>

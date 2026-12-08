// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/archimedean.hpp>
#include <vinecopulib/bicop/autodiff.hpp>

namespace vinecopulib {
//! @brief The Frank copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class FrankBicop : public AutodiffBicop<FrankBicop, ArchimedeanBicop>
{
public:
  // constructor
  FrankBicop();

  // link between Kendall's tau and the par_bicop parameter (also used for the
  // starting values of the BB8 family)
  Eigen::MatrixXd tau_to_parameters(const double& tau) override;

private:
  // density and h-function, for their values and derivatives
  friend class AutodiffBicop<FrankBicop, ArchimedeanBicop>;

  // With 1 - e^(-x) = x exprel(-x), the denominator of the density is
  // theta E, E = a + b > 0 for every theta, where
  // a = e^(-theta u1) u2 exprel(-theta u2) and
  // b = e^(-theta u2) (1 - u2) exprel(-theta (1 - u2)); then
  // c = exprel(-theta) e^(-theta u1) e^(-theta u2) / E^2 and h_1 = a / E. Every
  // factor of theta cancels, so both are smooth through theta = 0, and both
  // are products and quotients of positive terms.
  template<class T>
  static std::array<T, 3> terms(const T& u1, const T& u2, const T& theta)
  {
    namespace ad = tools_autodiff;
    T e1 = ad::exp(-theta * u1), e2 = ad::exp(-theta * u2);
    T a = e1 * u2 * ad::exprel(-theta * u2);
    T b = e2 * (1.0 - u2) * ad::exprel(-theta * (1.0 - u2));
    return { a, a + b, e1 * e2 };
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    auto t = terms(u1, u2, par[0]);
    return { T(0.0), ad::exprel(-par[0]) * t[2] / (t[1] * t[1]) };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    auto t = terms(u1, u2, par[0]);
    return { T(0.0), t[0] / t[1] };
  }

  // C = -log1p(-theta w) / theta with
  // w = u1 u2 exprel(-theta u1) exprel(-theta u2) / exprel(-theta), and
  // 1 - theta w = E / exprel(-theta) where theta w is not small
  template<class T>
  static std::array<T, 2> cdf_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T& theta = par[0];
    T x0 = ad::exprel(-theta);
    T w = u1 * u2 * ad::exprel(-theta * u1) * ad::exprel(-theta * u2) / x0;
    if (ad::value(theta * w) <= 0.5) {
      return { T(0.0), w * ad::log1prel(-theta * w) };
    }
    return { T(0.0), (ad::log(x0) - ad::log(terms(u1, u2, theta)[1])) / theta };
  }

  double parameters_to_tau(const Eigen::MatrixXd& par) override;

  // the Frank copula has no tail dependence in any corner
  Eigen::MatrixXd parameters_to_taildep(
    const Eigen::MatrixXd& parameters) override;

  Eigen::MatrixXd get_start_parameters(const double tau) override;
};

double
debye1(const double& x);
}

#include <vinecopulib/bicop/implementation/frank.ipp>

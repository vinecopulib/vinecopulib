// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/archimedean.hpp>
#include <vinecopulib/bicop/autodiff.hpp>

namespace vinecopulib {
//! @brief The Joe copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class JoeBicop : public AutodiffBicop<JoeBicop, ArchimedeanBicop>
{
public:
  // constructor
  JoeBicop();

  // link between Kendall's tau and the par_bicop parameter (also used for the
  // starting values of the BB families that contain the Joe copula)
  Eigen::MatrixXd tau_to_parameters(const double& tau) override;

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

  // inverse hfunction
  Eigen::VectorXd hinv1_raw(const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& parameters) override;

  // density and h-function, for their values and derivatives
  friend class AutodiffBicop<JoeBicop, ArchimedeanBicop>;

  // With l_i = log(1 - u_i), a = exp(theta l_1), b = exp(theta l_2) and
  // S = a + b - a b, c = (1 - u_1)^(theta - 1) (1 - u_2)^(theta - 1)
  // S^(1/theta - 2) (theta - 1 + S) and h_1 = (1 - u_1)^(theta - 1) (1 - b)
  // S^(1/theta - 1). Where S is small (near (1, 1)), it is formed in logs as
  // log S = m + r, with m the log of its larger term a or b (1 - a).
  //! the terms of the density and h-function shared by `pdf_parts` and
  //! `hfunc1_parts`
  template<class T>
  struct Terms
  {
    T l1, l2, lmb, log_s, r;
    bool small_s, a_dominates;
  };

  template<class T>
  static Terms<T> terms(const T& u1, const T& u2, const T& theta)
  {
    namespace ad = tools_autodiff;
    Terms<T> x;
    x.l1 = ad::log1p(-u1);
    x.l2 = ad::log1p(-u2);
    T la = theta * x.l1, lb = theta * x.l2;
    T ma = -ad::expm1(la), mb = -ad::expm1(lb);
    x.lmb = ad::log(mb);
    T p = ma * mb;
    x.small_s = ad::value(p) >= 0.5;
    x.a_dominates = false;
    if (!x.small_s) {
      x.log_s = ad::log1p(-p);
      return x;
    }
    T lbma = lb + ad::log(ma); // log of b (1 - a)
    x.a_dominates = ad::value(la) >= ad::value(lbma);
    x.r = x.a_dominates ? ad::log1p(ad::exp(lbma - la))
                        : ad::log1p(ad::exp(la - lbma));
    x.log_s = (x.a_dominates ? la : lbma) + x.r;
    return x;
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T& theta = par[0];
    auto x = terms(u1, u2, theta);
    auto lq = ad::add_exp(theta - 1.0, x.log_s);
    return { (theta - 1.0) * (x.l1 + x.l2) + (1.0 / theta - 2.0) * x.log_s +
               lq[0],
             lq[1] };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    const T& theta = par[0];
    auto x = terms(u1, u2, theta);
    // where a dominates, (theta - 1) l_1 cancels against log S = theta l_1 + r
    if (x.a_dominates) {
      return { x.lmb + (1.0 / theta - 1.0) * x.r, T(1.0) };
    }
    return { (theta - 1.0) * x.l1 + x.lmb + (1.0 / theta - 1.0) * x.log_s,
             T(1.0) };
  }

  double parameters_to_tau(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd parameters_to_taildep(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd get_start_parameters(const double tau) override;
};
}

double
qcondjoe(const double& q, const double& u, const double& de);

#include <vinecopulib/bicop/implementation/joe.ipp>

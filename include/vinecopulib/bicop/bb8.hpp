// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/archimedean.hpp>
#include <vinecopulib/bicop/autodiff.hpp>

namespace vinecopulib {
//! @brief The BB8 copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class Bb8Bicop : public AutodiffBicop<Bb8Bicop, ArchimedeanBicop>
{
public:
  // constructor
  Bb8Bicop();

private:
  // density and h-function, for their values and derivatives
  friend class AutodiffBicop<Bb8Bicop, ArchimedeanBicop>;

  // With x_i = 1 - delta u_i, a_i = x_i^theta, B_i = 1 - a_i,
  // K = (1 - delta)^theta, eta = 1 - K and P = B_1 B_2 / eta,
  // c = delta (x_1 x_2)^(theta - 1) (1 - P)^(1/theta - 2) (theta - P) / eta
  // h_1 = x_1^(theta - 1) (B_2 / eta) (1 - P)^(1/theta - 1) and
  // C = (1 - (1 - P)^(1/theta)) / delta. For small
  // delta, B_i and eta are formed as z E(z) with z = delta u_i or delta and
  // E(z) = (1 - (1 - z)^theta) / z, which is regular at z = 0. Where P is
  // close to 1, 1 - P = (a_1 B_s + a_2 B_1) / eta with B_s = 1 - s^theta and
  // s = (1 - delta) / x_1 is formed relative to its larger term.
  //! the terms of the density and h-function shared by `pdf_parts` and
  //! `hfunc1_parts`
  template<class T>
  struct Terms
  {
    T x1, x2, l1, l2; // x_i and log(x_i)
    T p, r2, e0;      // P, B_2 / eta and eta / delta
    T log_s, ex; // log(1 - P) and, where a_1 B_s dominates, log_s - theta l1
    bool large_p, d_dominates;
  };

  //! x^e as `{l, q}`: in l for a value, and in q (from
  //! `tools_autodiff::pow_log`) for derivatives
  static std::array<double, 2> power(double, double lx, double e)
  {
    return { e * lx, 1.0 };
  }

  template<int N, int O>
  static std::array<tools_autodiff::Jet<N, O>, 2> power(
    const tools_autodiff::Jet<N, O>& x,
    const tools_autodiff::Jet<N, O>& lx,
    const tools_autodiff::Jet<N, O>& e)
  {
    return { tools_autodiff::Jet<N, O>(0.0),
             tools_autodiff::pow_log(x, lx, e) };
  }

  //! E(z) = (1 - (1 - z)^theta) / z for z < 1/2, with lx = log(1 - z)
  template<class T>
  static T rel(const T& z, const T& lx, const T& theta)
  {
    namespace ad = tools_autodiff;
    return theta * ad::log1prel(-z) * ad::exprel(theta * lx);
  }

  //! `{log(x), 1 - x^theta}` for x = 1 - z
  template<class T>
  static std::array<T, 2> log_b(const T& z, const T& x, const T& theta)
  {
    namespace ad = tools_autodiff;
    if (ad::value(x) < 0.5) {
      T lx = ad::log(x);
      return { lx, 1.0 - ad::pow_log(x, lx, theta) };
    }
    T lx = ad::log1p(-z);
    return { lx, -ad::expm1(theta * lx) };
  }

  //! (x_1 / x_2)^theta
  template<class T>
  static T ratio(const T& x1, const T& x2, const T& theta)
  {
    return tools_autodiff::pow_ratio(
      std::array<T, 1>{ x1 }, std::array<T, 1>{ x2 }, theta)[0];
  }

  template<class T>
  static Terms<T> terms(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T &theta = par[0], &delta = par[1];
    Terms<T> x;
    const T omd = 1.0 - delta;
    const T z1 = delta * u1, z2 = delta * u2;
    x.x1 = omd + delta * (1.0 - u1);
    x.x2 = omd + delta * (1.0 - u2);
    T b1;
    if (ad::value(delta) < 0.5) {
      x.l1 = ad::log1p(-z1);
      x.l2 = ad::log1p(-z2);
      x.e0 = rel(delta, ad::log1p(-delta), theta);
      b1 = z1 * rel(z1, x.l1, theta);
      x.r2 = u2 * rel(z2, x.l2, theta) / x.e0;
    } else {
      auto lb1 = log_b(z1, x.x1, theta), lb2 = log_b(z2, x.x2, theta);
      x.l1 = lb1[0];
      x.l2 = lb2[0];
      b1 = lb1[1];
      T eta = 1.0 - ad::powmix(omd, T(1.0), theta);
      x.e0 = eta / delta;
      x.r2 = lb2[1] / eta;
    }
    x.p = b1 * x.r2;
    x.large_p = ad::value(x.p) > 0.9;
    x.d_dominates = false;
    if (!x.large_p) {
      x.log_s = ad::log1p(-x.p);
      return x;
    }
    T log_eta = ad::log(delta * x.e0);
    T rho = delta * (1.0 - u1) / x.x1; // 1 - s
    T bs = (ad::value(rho) >= 0.5) ? 1.0 - ad::powmix(omd / x.x1, T(1.0), theta)
                                   : -ad::expm1(theta * ad::log1p(-rho));
    T t = ratio(x.x1, x.x2, theta);
    x.d_dominates = ad::value(t) * ad::value(bs) > ad::value(b1);
    if (x.d_dominates) {
      x.ex = ad::log(bs + ratio(x.x2, x.x1, theta) * b1) - log_eta;
      x.log_s = theta * x.l1 + x.ex;
    } else {
      x.log_s = theta * x.l2 + ad::log(b1 + t * bs) - log_eta;
    }
    return x;
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    const T& theta = par[0];
    auto x = terms(u1, u2, par);
    auto pw = power(x.x1 * x.x2, x.l1 + x.l2, theta - 1.0);
    T l = pw[0] + (1.0 / theta - 2.0) * x.log_s, q = pw[1] / x.e0;
    if (!x.large_p) {
      return { l, (theta - x.p) * q };
    }
    auto lq = tools_autodiff::add_exp(theta - 1.0, x.log_s);
    return { l + lq[0], lq[1] * q };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    const T& theta = par[0];
    auto x = terms(u1, u2, par);
    // where a_1 B_s dominates, the factor x_1^(theta - 1) cancels against
    // (1 - P)^(1/theta - 1) = x_1^(1 - theta) exp((1/theta - 1) ex)
    if (x.d_dominates) {
      return { (1.0 / theta - 1.0) * x.ex, x.r2 };
    }
    auto pw = power(x.x1, x.l1, theta - 1.0);
    return { pw[0] + (1.0 / theta - 1.0) * x.log_s, pw[1] * x.r2 };
  }

  template<class T>
  static std::array<T, 2> cdf_parts(const T& u1, const T& u2, const T* par)
  {
    auto x = terms(u1, u2, par);
    return { T(0.0), -tools_autodiff::expm1(x.log_s / par[0]) / par[1] };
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

#include <vinecopulib/bicop/implementation/bb8.ipp>

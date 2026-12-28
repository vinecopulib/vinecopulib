// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/autodiff.hpp>
#include <vinecopulib/bicop/extreme_value.hpp>

namespace vinecopulib {
//! @brief The Tawn copula.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class TawnBicop : public AutodiffBicop<TawnBicop, ExtremeValueBicop>
{
public:
  // constructor
  TawnBicop();

private:
  // the Pickands dependence function and its second derivative
  double pickands(const double& t,
                  const Eigen::Ref<const Eigen::VectorXd>& parameters) override;

  double pickands_derivative2(
    const double& t,
    const Eigen::Ref<const Eigen::VectorXd>& parameters) override;

  double pickands_peak(
    const Eigen::Ref<const Eigen::VectorXd>& parameters) override;

  // density and h-functions, for their values and derivatives
  friend class AutodiffBicop<TawnBicop, ExtremeValueBicop>;
  static constexpr int num_parameters = 3;

  Eigen::VectorXd hfunc2_raw(const Eigen::MatrixXd& u,
                             const Eigen::MatrixXd& parameters) override;

  Eigen::VectorXd hfunc2_deriv_raw(const Eigen::MatrixXd& u,
                                   const Eigen::MatrixXd& parameters,
                                   const std::string& deriv) override;

  Eigen::VectorXd hfunc2_deriv2_raw(const Eigen::MatrixXd& u,
                                    const Eigen::MatrixXd& parameters,
                                    const std::string& deriv) override;

  // With x = -log(u1), y = -log(u2) and l = -log C = (1 - psi1) x +
  // (1 - psi2) y + ((psi1 x)^theta + (psi2 y)^theta)^(1/theta), let s be the
  // side with the smaller S = psi_s z_s and g the other (B = psi_g z_g),
  // r = S / B, q = r^theta, k = (theta - 1) / theta, E = (1 + q)^(-k) - 1 and
  // W = r^(theta - 1) (1 + q)^(-k). Then
  //   log K = x + y - l = B (r - q) - B (1 + q) E   (both terms >= 0),
  //   l_s = dl/dz_s = 1 - psi_s (1 - W),  l_g = dl/dz_g = 1 + psi_g E,
  //   c = K (l_s l_g + (theta - 1) psi_s W / ((1 + q) z_g)),
  //   h_1 = K u2 dl/dx,  h_2 = K u1 dl/dy,  C = K u1 u2.
  // Where psi_s r^(theta - 1) is tiny (including psi_s = 0) it is formed
  // directly as psi_s^theta (B / z_s)^(1 - theta), which is continuous with
  // its derivatives through psi_s = 0; elsewhere every term carries its exact
  // factor theta - 1 near independence.
  //! the terms of the density and h-functions shared by `pdf_parts`,
  //! `hfunc1_parts` and `hfunc2_parts`
  template<class T>
  struct Terms
  {
    T log_k, p, l1, l2; // log K, c / K, dl/dx, dl/dy
  };

  template<class T>
  static Terms<T> terms(const T& u1, const T& u2, const T* par)
  {
    namespace ad = tools_autodiff;
    const T &psi1 = par[0], &psi2 = par[1], &theta = par[2];
    T x = -ad::log(u1), y = -ad::log(u2);
    T a = psi1 * x, b = psi2 * y;
    const bool s1 = ad::value(a) <= ad::value(b); // u1 is on the small side
    const T &ps = s1 ? psi1 : psi2, &zs = s1 ? x : y, &S = s1 ? a : b;
    const T &pg = s1 ? psi2 : psi1, &zg = s1 ? y : x, &B = s1 ? b : a;
    Terms<T> out;
    if (ad::value(B) == 0.0) { // psi1 = psi2 = 0: independence
      out.log_k = T(0.0);
      out.p = out.l1 = out.l2 = T(1.0);
      return out;
    }
    T r = S / B, k = (theta - 1.0) / theta;
    T q, E, b_rmq, ps_w, ls;
    if (ad::value(r) >= 1e-50) {
      auto pe = ad::pow_ratio(
        std::array<T, 2>{ ps, zs }, std::array<T, 2>{ pg, zg }, theta - 1.0);
      const T &p = pe[0], &em = pe[1]; // r^(theta - 1) and r^(theta - 1) - 1
      q = r * p;
      E = ad::expm1(-k * ad::log1p(q));
      b_rmq = -S * em;
      T W = p * (1.0 + E);
      ps_w = ps * W;
      // 1 - W is small near independence and W is small near psi_s = 1
      ls = (ad::value(W) > 0.5) ? 1.0 + ps * (em + E * p) : (1.0 - ps) + ps_w;
    } else {
      T psp = ad::powmix(ps, B / zs, theta); // psi_s r^(theta - 1)
      T bq = zs * psp;
      q = bq / B;
      E = ad::expm1(-k * ad::log1p(q));
      b_rmq = S - bq;
      ps_w = psp * (1.0 + E);
      ls = (1.0 - ps) + ps_w;
    }
    T lg = 1.0 + pg * E;
    out.log_k = b_rmq - B * (1.0 + q) * E;
    out.p = ls * lg + (theta - 1.0) * ps_w / ((1.0 + q) * zg);
    out.l1 = s1 ? ls : lg;
    out.l2 = s1 ? lg : ls;
    return out;
  }

  template<class T>
  static std::array<T, 2> pdf_parts(const T& u1, const T& u2, const T* par)
  {
    auto z = terms(u1, u2, par);
    return { z.log_k, z.p };
  }

  template<class T>
  static std::array<T, 2> hfunc1_parts(const T& u1, const T& u2, const T* par)
  {
    auto z = terms(u1, u2, par);
    return { z.log_k, u2 * z.l1 };
  }

  template<class T>
  static std::array<T, 2> cdf_parts(const T& u1, const T& u2, const T* par)
  {
    return { terms(u1, u2, par).log_k, u1 * u2 };
  }

  template<class T>
  static std::array<T, 2> hfunc2_parts(const T& u1, const T& u2, const T* par)
  {
    auto z = terms(u1, u2, par);
    return { z.log_k, u1 * z.l2 };
  }

  Eigen::MatrixXd tau_to_parameters(const double& tau) override;

  Eigen::MatrixXd get_start_parameters(const double) override;

  void flip() override;
};
}

#include <vinecopulib/bicop/implementation/tawn.ipp>

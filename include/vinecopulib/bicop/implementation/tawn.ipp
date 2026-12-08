// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <vinecopulib/misc/tools_eigen.hpp>
#include <vinecopulib/misc/tools_integration.hpp>
#include <vinecopulib/misc/tools_stl.hpp>

namespace vinecopulib {
inline TawnBicop::TawnBicop()
{
  family_ = BicopFamily::tawn;
  parameters_ = Eigen::VectorXd(3);
  parameters_lower_bounds_ = Eigen::VectorXd(3);
  parameters_upper_bounds_ = Eigen::VectorXd(3);
  parameters_ << 1, 1, 1; // independence copula, gumbel for parameters_(2) != 1
  parameters_lower_bounds_ << 0, 0, 1;
  parameters_upper_bounds_ << 1, 1, 60;
}

inline double
TawnBicop::pickands(const double& t,
                    const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  // psi_i = 0 is a 0/0 form; clamped off zero
  double psi1 = std::fmax(parameters(0), 1e-10);
  double psi2 = std::fmax(parameters(1), 1e-10);
  double theta = parameters(2);

  double temp = std::pow(psi2 * t, theta) + std::pow(psi1 * (1 - t), theta);
  return (1 - psi1) * (1 - t) + (1 - psi2) * t + std::pow(temp, 1 / theta);
}

inline double
TawnBicop::pickands_derivative2(
  const double& t,
  const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  // psi_i = 0 is a 0/0 form; clamped off zero
  double psi1 = std::fmax(parameters(0), 1e-10);
  double psi2 = std::fmax(parameters(1), 1e-10);
  double theta = parameters(2);

  // With x = (psi2 t)^theta and y = (psi1 (1-t))^theta,
  //
  //   A''(t) = (theta - 1) * (x + y)^(1/theta - 2) * x * y / (t (1-t))^2,
  //
  // because x * y is the exact simplification of (x + y) * temp3 - temp2^2 for
  // this Pickands function. That form is manifestly non-negative (A is convex)
  // and free of the cancellation the two-term version suffers. Evaluate it in
  // logs: for small psi the powers reach 1e-180, where (x + y)^(1/theta - 2)
  // overflows on its own.
  const double log_x = theta * std::log(psi2 * t);
  const double log_y = theta * std::log(psi1 * (1 - t));
  if (!std::isfinite(log_x) || !std::isfinite(log_y)) {
    return 0.0; // psi1 or psi2 is 0, or t is 0 or 1: A is linear there
  }
  const double hi = std::max(log_x, log_y);
  const double log_sum =
    hi + tools_stl::log1p(std::exp(std::min(log_x, log_y) - hi));
  return std::exp(std::log(theta - 1) + (1 / theta - 2) * log_sum + log_x +
                  log_y - 2 * std::log(t) - 2 * tools_stl::log1p(-t));
}

inline double
TawnBicop::pickands_peak(const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  // A'' peaks where the two powers in A balance, (psi2 t)^theta =
  // (psi1 (1-t))^theta. For psi1 << psi2 that is a long way from 1/2.
  const double psi1 = parameters(0);
  const double psi2 = parameters(1);
  const double sum = psi1 + psi2;
  return (sum > 0.0) ? psi1 / sum : 0.5;
}

inline Eigen::VectorXd
TawnBicop::hfunc2_raw(const Eigen::MatrixXd& u,
                      const Eigen::MatrixXd& parameters)
{
  return values<Hfunc2>(u, parameters).cwiseMin(1.0);
}

inline Eigen::VectorXd
TawnBicop::hfunc2_deriv_raw(const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& parameters,
                            const std::string& deriv)
{
  return leaf<Hfunc2>(u, parameters, deriv);
}

inline Eigen::VectorXd
TawnBicop::hfunc2_deriv2_raw(const Eigen::MatrixXd& u,
                             const Eigen::MatrixXd& parameters,
                             const std::string& deriv)
{
  return leaf<Hfunc2>(u, parameters, deriv);
}

//! Three starting values: equal asymmetry weights (0.5, 0.5) with
//! `theta = 1 + 6 |tau|`, as in VineCopula's `BiCopEst.R`, and the dependence
//! on either side, with weights (0.9, 2 |tau|) or (2 |tau|, 0.9) and
//! `theta = 2`, which roughly match Kendall's tau. A start that fits worse
//! than independence can drift to a zero weight, where the likelihood is that
//! of independence whatever the other parameters. Capping the weights at 0.9
//! keeps these starts off the upper bound, which the optimizer leaves slowly.
inline Eigen::MatrixXd
TawnBicop::get_start_parameters(const double tau)
{
  const double t = std::fabs(tau);
  const double psi = std::min(0.9, 2 * t);
  Eigen::MatrixXd par(3, 3);
  par << 0.5, 0.9, psi, 0.5, psi, 0.9, 1.0 + 6.0 * t, 2.0, 2.0;
  return par.cwiseMax(parameters_lower_bounds_.replicate(1, 3))
    .cwiseMin(parameters_upper_bounds_.replicate(1, 3));
}

inline Eigen::MatrixXd
TawnBicop::tau_to_parameters(const double& tau)
{
  return no_tau_to_parameters(tau);
}

inline void
TawnBicop::flip()
{
  std::swap(parameters_(0), parameters_(1));
}

}

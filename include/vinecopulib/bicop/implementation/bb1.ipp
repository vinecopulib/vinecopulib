// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <vinecopulib/misc/tools_eigen.hpp>

namespace vinecopulib {
inline Bb1Bicop::Bb1Bicop()
{
  family_ = BicopFamily::bb1;
  parameters_ = Eigen::VectorXd(2);
  parameters_lower_bounds_ = Eigen::VectorXd(2);
  parameters_upper_bounds_ = Eigen::VectorXd(2);
  parameters_ << 0, 1;
  parameters_lower_bounds_ << 0, 1;
  parameters_upper_bounds_ << 7, 7;
}

inline double
Bb1Bicop::parameters_to_tau(const Eigen::MatrixXd& parameters)
{
  return 1 - 2 / (parameters(1) * (parameters(0) + 2));
}

inline Eigen::MatrixXd
Bb1Bicop::parameters_to_taildep(const Eigen::MatrixXd& par)
{
  double theta = par(0);
  double delta = par(1);
  Eigen::MatrixXd taildep = Eigen::MatrixXd::Zero(2, 2);
  taildep(0, 0) = std::pow(2.0, -1.0 / (theta * delta)); // lower tail dep.
  taildep(1, 1) = 2 - std::pow(2.0, 1.0 / delta);        // upper tail dep.
  return taildep;
}

inline Eigen::MatrixXd
Bb1Bicop::tau_to_parameters(const double& tau)
{
  return no_tau_to_parameters(tau);
}

//! A starting value on the level curve of Kendall's tau,
//! `delta = 2 / ((1 - tau) (theta + 2))`, halfway between the Gumbel end
//! (`theta = 0`) and the Clayton end (`delta = 1`).
inline Eigen::MatrixXd
Bb1Bicop::get_start_parameters(const double tau)
{
  const double t = std::fabs(tau);
  const double theta = std::min(t / (1 - t), parameters_upper_bounds_(0));
  Eigen::VectorXd par(2);
  par << theta, 2 / ((1 - t) * (theta + 2));
  return par.cwiseMax(parameters_lower_bounds_)
    .cwiseMin(parameters_upper_bounds_);
}
}

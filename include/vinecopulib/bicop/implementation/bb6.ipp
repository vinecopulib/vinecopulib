// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <vinecopulib/bicop/joe.hpp>
#include <vinecopulib/misc/tools_integration.hpp>
#include <vinecopulib/misc/tools_stl.hpp>

namespace vinecopulib {
inline Bb6Bicop::Bb6Bicop()
{
  family_ = BicopFamily::bb6;
  parameters_ = Eigen::VectorXd(2);
  parameters_lower_bounds_ = Eigen::VectorXd(2);
  parameters_upper_bounds_ = Eigen::VectorXd(2);
  parameters_ << 1, 1;
  parameters_lower_bounds_ << 1, 1;
  parameters_upper_bounds_ << 6, 8;
}

inline double
Bb6Bicop::parameters_to_tau(const Eigen::MatrixXd& parameters)
{
  double theta = parameters(0);
  double delta = parameters(1);
  auto f = [&theta, &delta](const double& v) {
    double res =
      -4 * (1 - v - std::pow(1 - v, -theta) + std::pow(1 - v, -theta) * v);
    return 1 / (delta * theta) * tools_stl::log1p(-std::pow(1 - v, theta)) *
           res;
  };
  return 1 + tools_integration::integrate_zero_to_one(f);
}

inline Eigen::MatrixXd
Bb6Bicop::parameters_to_taildep(const Eigen::MatrixXd& par)
{
  double theta = par(0);
  double delta = par(1);
  Eigen::MatrixXd taildep = Eigen::MatrixXd::Zero(2, 2);
  taildep(1, 1) = 2 - std::pow(2.0, 1.0 / (theta * delta)); // upper tail dep.
  return taildep;
}

inline Eigen::MatrixXd
Bb6Bicop::tau_to_parameters(const double& tau)
{
  return no_tau_to_parameters(tau);
}

//! A starting value on the level curve of Kendall's tau,
//! `tau = 1 - (1 - tau_Joe(theta)) / delta`: the Gumbel end (`theta = 1`), or
//! where `delta` reaches its upper bound.
inline Eigen::MatrixXd
Bb6Bicop::get_start_parameters(const double tau)
{
  const double t = std::fabs(tau);
  Eigen::VectorXd par(2);
  par << 1.0, 1 / (1 - t);
  if (par(1) > parameters_upper_bounds_(1)) {
    par(1) = parameters_upper_bounds_(1);
    par(0) = JoeBicop().tau_to_parameters(1 - par(1) * (1 - t))(0);
  }
  return par.cwiseMax(parameters_lower_bounds_)
    .cwiseMin(parameters_upper_bounds_);
}
}

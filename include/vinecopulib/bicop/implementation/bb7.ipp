// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <vinecopulib/bicop/joe.hpp>
#include <vinecopulib/misc/tools_integration.hpp>
#include <vinecopulib/misc/tools_stl.hpp>

namespace vinecopulib {
inline Bb7Bicop::Bb7Bicop()
{
  family_ = BicopFamily::bb7;
  parameters_ = Eigen::VectorXd(2);
  parameters_lower_bounds_ = Eigen::VectorXd(2);
  parameters_upper_bounds_ = Eigen::VectorXd(2);
  parameters_ << 1, 1;
  parameters_lower_bounds_ << 1, 0.01;
  parameters_upper_bounds_ << 6, 25;
}

inline double
Bb7Bicop::parameters_to_tau(const Eigen::MatrixXd& parameters)
{
  double theta = parameters(0);
  double delta = parameters(1);
  auto f = [&theta, &delta](const double& v) {
    // expm1/log1p rather than pow(., -delta) - 1, which loses every digit as
    // v -> 1 and underflows to exactly zero.
    const double log1mv = tools_stl::log1p(-v);
    const double tmp = std::exp(theta * log1mv);
    const double log1mtmp = tools_stl::log1p(-tmp);
    const double res = -4 * std::expm1(-delta * log1mtmp) / (theta * delta);
    return res / std::exp((theta - 1) * log1mv + (-delta - 1) * log1mtmp);
  };
  return 1 + tools_integration::integrate_zero_to_one(f);
}

inline Eigen::MatrixXd
Bb7Bicop::parameters_to_taildep(const Eigen::MatrixXd& par)
{
  double theta = par(0);
  double delta = par(1);
  Eigen::MatrixXd taildep = Eigen::MatrixXd::Zero(2, 2);
  taildep(0, 0) = std::pow(2.0, -1.0 / delta);    // lower tail dependence
  taildep(1, 1) = 2 - std::pow(2.0, 1.0 / theta); // upper tail dependence
  return taildep;
}

inline Eigen::MatrixXd
Bb7Bicop::tau_to_parameters(const double& tau)
{
  return no_tau_to_parameters(tau);
}

//! Two starting values: the Joe end (`delta` at its lower bound, upper tail
//! dependence only, matching Kendall's tau), and halfway between it and the
//! Clayton end (`theta = 1`, lower tail dependence only, matching Kendall's
//! tau). The Clayton end itself is a boundary where the likelihood often has
//! a local maximum of its own.
inline Eigen::MatrixXd
Bb7Bicop::get_start_parameters(const double tau)
{
  const double t = std::fabs(tau);
  const double theta = JoeBicop().tau_to_parameters(t)(0);
  const double delta = 2 * t / (1 - t);
  Eigen::MatrixXd par(2, 2);
  par << theta, (1.0 + theta) / 2, parameters_lower_bounds_(1),
    (parameters_lower_bounds_(1) + delta) / 2;
  return par.cwiseMax(parameters_lower_bounds_.replicate(1, 2))
    .cwiseMin(parameters_upper_bounds_.replicate(1, 2));
}

//! Clayton at `theta = 1`.
inline std::vector<std::pair<BicopFamily, Eigen::VectorXd>>
Bb7Bicop::get_nested_families() const
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  return { { BicopFamily::clayton,
             (Eigen::VectorXd(2) << 1.0, nan).finished() } };
}
}

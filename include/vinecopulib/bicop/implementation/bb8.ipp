// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <vinecopulib/bicop/frank.hpp>
#include <vinecopulib/bicop/joe.hpp>
#include <vinecopulib/misc/tools_integration.hpp>
#include <vinecopulib/misc/tools_stl.hpp>

namespace vinecopulib {
inline Bb8Bicop::Bb8Bicop()
{
  family_ = BicopFamily::bb8;
  parameters_ = Eigen::VectorXd(2);
  parameters_lower_bounds_ = Eigen::VectorXd(2);
  parameters_upper_bounds_ = Eigen::VectorXd(2);
  parameters_ << 1, 1;
  parameters_lower_bounds_ << 1, 1e-4;
  parameters_upper_bounds_ << 8, 1;
}

inline double
Bb8Bicop::parameters_to_tau(const Eigen::MatrixXd& parameters)
{
  double theta = parameters(0);
  double delta = parameters(1);
  auto f = [theta, delta](const double t) {
    // log1p(-exp(.)) differences rather than log of a ratio: the ratio rounds
    // to exactly 1 as t -> 1/delta, and the logarithm then returns 0.
    const double log1mtd = tools_stl::log1p(-t * delta);
    const double num = tools_stl::log1p(-std::exp(theta * log1mtd));
    const double den =
      tools_stl::log1p(-std::exp(theta * tools_stl::log1p(-delta)));
    return (num - den) * (1 - t * delta - std::exp((1 - theta) * log1mtd));
  };
  return 1 - 4 / (delta * theta) * tools_integration::integrate_zero_to_one(f);
}

inline Eigen::MatrixXd
Bb8Bicop::parameters_to_taildep(const Eigen::MatrixXd& par)
{
  double theta = par(0);
  double delta = par(1);
  Eigen::MatrixXd taildep = Eigen::MatrixXd::Zero(2, 2);
  // BB8 only has upper tail dependence in the limiting case delta = 1
  // (where it reduces to the Joe copula), and none otherwise.
  if (delta >= 1.0) {
    taildep(1, 1) = 2 - std::pow(2.0, 1.0 / theta);
  }
  return taildep;
}

inline Eigen::MatrixXd
Bb8Bicop::tau_to_parameters(const double& tau)
{
  return no_tau_to_parameters(tau);
}

//! Two starting values: near the Joe end (`delta = 1`, `theta` matching
//! Kendall's tau), and the Frank end (`theta` at its upper bound, `delta` such
//! that `theta * delta` is close to the Frank parameter matching Kendall's
//! tau). The Joe end itself is a boundary where the likelihood is not
//! differentiable and often has a local maximum of its own.
inline Eigen::MatrixXd
Bb8Bicop::get_start_parameters(const double tau)
{
  const double t = std::fabs(tau);
  const double theta_max = parameters_upper_bounds_(0);
  const double eta = FrankBicop().tau_to_parameters(t)(0);
  Eigen::MatrixXd par(2, 2);
  par << JoeBicop().tau_to_parameters(t)(0), theta_max, 0.99,
    -std::expm1(-eta / theta_max);
  return par.cwiseMax(parameters_lower_bounds_.replicate(1, 2))
    .cwiseMin(parameters_upper_bounds_.replicate(1, 2));
}

//! Joe at `delta = 1`.
inline std::vector<std::pair<BicopFamily, Eigen::VectorXd>>
Bb8Bicop::get_nested_families() const
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  return { { BicopFamily::joe, (Eigen::VectorXd(2) << nan, 1.0).finished() } };
}
}

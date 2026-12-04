// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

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
Bb8Bicop::generator(const double& u,
                    const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  double theta = parameters(0);
  double delta = parameters(1);
  double res = (1 - std::pow(1 - delta * u, theta));
  return -std::log(res / (1 - std::pow(1 - delta, theta)));
}

inline double
Bb8Bicop::generator_inv(const double& u,
                        const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  double theta = parameters(0);
  double delta = parameters(1);
  double res = std::exp(-u) * (std::pow(1 - delta, theta) - 1);
  return (1 - std::pow(1 + res, 1 / theta)) / delta;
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
}

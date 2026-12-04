// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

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
Bb7Bicop::generator(const double& u,
                    const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  double theta = parameters(0);
  double delta = parameters(1);
  return std::pow(1 - std::pow(1 - u, theta), -delta) - 1;
}

inline double
Bb7Bicop::generator_inv(const double& u,
                        const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  double theta = parameters(0);
  double delta = parameters(1);
  return 1 - std::pow(1 - std::pow(1 + u, -1 / delta), 1 / theta);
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
}

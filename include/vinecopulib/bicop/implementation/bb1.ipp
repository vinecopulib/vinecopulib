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
Bb1Bicop::generator(const double& u,
                    const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  return std::pow(std::pow(u, -parameters(0)) - 1, parameters(1));
}

inline double
Bb1Bicop::generator_inv(const double& u,
                        const Eigen::Ref<const Eigen::VectorXd>& parameters)
{
  return std::pow(std::pow(u, 1 / parameters(1)) + 1, -1 / parameters(0));
}

inline Eigen::VectorXd
Bb1Bicop::cdf(const Eigen::MatrixXd& u, const Eigen::MatrixXd& parameters)
{
  auto f = [](const double& u1,
              const double& u2,
              const Eigen::Ref<const Eigen::VectorXd>& par) {
    auto z = terms<double>(u1, u2, par.data());
    return std::exp(-z.xm - z.L);
  };
  return tools_eigen::binaryExpr_or_nan(u, parameters, f);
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
}

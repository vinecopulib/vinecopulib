// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <vinecopulib/misc/tools_eigen.hpp>
#include <vinecopulib/misc/tools_integration.hpp>

namespace vinecopulib {
inline Eigen::VectorXd
ExtremeValueBicop::hinv1_raw(const Eigen::MatrixXd& u,
                             const Eigen::MatrixXd& parameters)
{
  return hinv1_num_raw(u, parameters);
}

inline Eigen::VectorXd
ExtremeValueBicop::hinv2_raw(const Eigen::MatrixXd& u,
                             const Eigen::MatrixXd& parameters)
{
  return hinv2_num_raw(u, parameters);
}

inline double
ExtremeValueBicop::pickands_peak(
  const Eigen::Ref<const Eigen::VectorXd>& /* parameters */)
{
  return 0.5;
}

inline double
ExtremeValueBicop::parameters_to_tau(const Eigen::MatrixXd& par)
{
  auto f = [this, &par](const double t) {
    double A = pickands(t, par.col(0));
    double A2 = pickands_derivative2(t, par.col(0));
    return t * (1 - t) * A2 / A;
  };
  // A'' concentrates in a narrow peak, ~2% of the interval wide at Tawn's
  // theta = 60 and narrower still as the parameters grow asymmetric, so the
  // integral is split at the peak.
  return tools_integration::integrate_zero_to_one_split(
    f, pickands_peak(par.col(0)));
}

inline Eigen::MatrixXd
ExtremeValueBicop::parameters_to_taildep(const Eigen::MatrixXd& par)
{
  // extreme-value copulas have no lower tail dependence; the upper tail
  // dependence coefficient is 2 * (1 - A(0.5)), where A is the Pickands
  // dependence function.
  Eigen::MatrixXd taildep = Eigen::MatrixXd::Zero(2, 2);
  taildep(1, 1) = 2 * (1 - pickands(0.5, par.col(0)));
  return taildep;
}
}

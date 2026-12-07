// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vinecopulib/bicop/parametric.hpp>

namespace vinecopulib {
//! @brief An abstract class for extreme value copula families.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Joe, Harry. Dependence modeling with copulas. CRC Press, 2014.
class ExtremeValueBicop : public ParBicop
{
private:
  // inverse h-functions (`parameters` is m x p, m in {1, n}; a single row is
  // broadcast to all observations)
  Eigen::VectorXd hinv1_raw(const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& parameters) override;

  Eigen::VectorXd hinv2_raw(const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& parameters) override;

  // the Pickands dependence function and its second derivative; `parameters`
  // is a single parameter set (a p x 1 column)
  virtual double pickands(
    const double& t,
    const Eigen::Ref<const Eigen::VectorXd>& parameters) = 0;

  virtual double pickands_derivative2(
    const double& t,
    const Eigen::Ref<const Eigen::VectorXd>& parameters) = 0;

  // where A'' peaks; `parameters_to_tau` splits its integral there, because the
  // peak can be far narrower than any subdivision reachable from [0, 1]
  virtual double pickands_peak(
    const Eigen::Ref<const Eigen::VectorXd>& parameters);

  // link between Kendall's tau and the par_bicop parameter
  double parameters_to_tau(const Eigen::MatrixXd& par) override;

  Eigen::MatrixXd parameters_to_taildep(const Eigen::MatrixXd& par) override;
};
}

#include <vinecopulib/bicop/implementation/extreme_value.ipp>

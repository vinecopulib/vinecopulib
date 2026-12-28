// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <vector>
#include <vinecopulib/bicop/kernel.hpp>

namespace vinecopulib {
//! @brief The transformation local-constant likelihood estimator.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Nagler, Thomas. *kdecopula: An R Package for the Kernel Estimation of
//! Copula Densities*. arXiv:1603.04229 [stat.CO], 2016
class TllBicop : public KernelBicop
{
public:
  TllBicop();

protected:
  Eigen::MatrixXd fit_local_likelihood(const Eigen::VectorXd& nodes,
                                       const Eigen::MatrixXd& x_data,
                                       const Eigen::Matrix2d& B,
                                       const std::string& method,
                                       const Eigen::VectorXd& weights);

private:
  static Eigen::VectorXd multiplicity(const Eigen::MatrixXd& x, double scale);

  //! The kernel-weighted moments of the observations around a grid point, in
  //! whitened differences from it.
  struct LocalMoments
  {
    double kernel = 0.0; //!< sum of the kernel
    double weight = 0.0; //!< sum of the kernel times the weights
    Eigen::Vector2d mean = Eigen::Vector2d::Zero();
    Eigen::Matrix2d scatter = Eigen::Matrix2d::Zero(); //!< about the mean
  };

  static std::vector<LocalMoments> local_moments(
    const Eigen::VectorXd& nodes,
    const Eigen::MatrixXd& x_data,
    const Eigen::Matrix2d& root,
    int order,
    const Eigen::VectorXd& weights);

  Eigen::Matrix2d select_bandwidth(const Eigen::MatrixXd& psobs,
                                   const Eigen::MatrixXd& x,
                                   const std::string& method,
                                   const Eigen::VectorXd& weights);

  double calculate_infl(const size_t& n,
                        const double& f0,
                        const Eigen::Vector2d& mu,
                        const Eigen::Matrix2d& S,
                        const double& det_irB,
                        const std::string& method,
                        const double& weight);

  void fit(const Eigen::MatrixXd& data,
           std::string method,
           double mult,
           size_t grid_size,
           const Eigen::VectorXd& weights) override;
};
}

#include <vinecopulib/bicop/implementation/tll.ipp>

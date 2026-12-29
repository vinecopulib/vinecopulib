// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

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
  Eigen::Matrix2d select_bandwidth(const Eigen::MatrixXd& x,
                                   const std::string& method,
                                   const Eigen::VectorXd& weights,
                                   const Eigen::MatrixXd& observations);

  //! The local fits at the evaluation points. Points, observations and moments
  //! are in the coordinates whitened by the bandwidth.
  struct LocalFit
  {
    Eigen::MatrixXd points;
    Eigen::MatrixXd data;
    Eigen::VectorXd density;
    Eigen::VectorXd mass; //!< sum of the weighted kernels, one at zero
    Eigen::MatrixXd mean; //!< kernel-weighted mean, less the point
    std::vector<Eigen::Matrix2d> precision; //!< inverse local covariance
  };

  LocalFit fit_local_likelihood(const Eigen::MatrixXd& x,
                                const Eigen::MatrixXd& x_data,
                                const Eigen::Matrix2d& B,
                                const std::string& method,
                                const Eigen::VectorXd& weights);

  static double count_parameters(const LocalFit& fit,
                                 const Eigen::VectorXd& c,
                                 double floor,
                                 const Eigen::VectorXd& grid_points,
                                 const Eigen::MatrixXd& u,
                                 const std::string& method,
                                 const Eigen::VectorXd& weights);

private:
  static double regularization();

  static Eigen::VectorXd gaussian_kernel_2d(const Eigen::MatrixXd& x);

  static Eigen::VectorXd multiplicity(const Eigen::MatrixXd& x,
                                      double scale,
                                      const Eigen::VectorXd& weights);

  void fit(const Eigen::MatrixXd& data,
           std::string method,
           double mult,
           size_t grid_size,
           const Eigen::VectorXd& weights) override;
};
}

#include <vinecopulib/bicop/implementation/tll.ipp>

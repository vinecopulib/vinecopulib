// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <array>
#include <utility>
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
                                   const Eigen::MatrixXd& observations,
                                   const std::vector<size_t>& order = {});

  std::pair<Eigen::MatrixXd, Eigen::MatrixXd> fit_local_likelihood(
    const Eigen::VectorXd& nodes,
    const Eigen::MatrixXd& x_data,
    const Eigen::Matrix2d& B,
    const std::string& method,
    const Eigen::VectorXd& weights);

  static Eigen::VectorXd multiplicity(const Eigen::MatrixXd& x,
                                      const Eigen::VectorXd& weights,
                                      const std::vector<size_t>& order = {});

private:
  static double regularization();

  //! The kernel-weighted moments of the observations around the nodes.
  struct LocalMoments
  {
    //! for `p` and `q`, the sums of `weight * kernel * d1^p * d2^q` over the
    //! observations, with `d1` and `d2` their differences from a node
    std::array<std::array<Eigen::MatrixXd, 3>, 3> sums;
    Eigen::MatrixXd kernel; //!< sums of the kernel
  };

  static LocalMoments local_moments(const Eigen::VectorXd& nodes,
                                    const Eigen::MatrixXd& x_data,
                                    const Eigen::Matrix2d& root,
                                    int order,
                                    const Eigen::VectorXd& weights);

  void fit(const Eigen::MatrixXd& data,
           std::string method,
           double mult,
           size_t grid_size,
           const Eigen::VectorXd& weights) override;
};
}

#include <vinecopulib/bicop/implementation/tll.ipp>

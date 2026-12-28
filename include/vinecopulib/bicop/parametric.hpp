// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <functional>
#include <vinecopulib/bicop/abstract.hpp>

namespace vinecopulib {

//! @brief An abstract class for parametric copula families.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
class ParBicop : public AbstractBicop
{
  friend class Bicop;

protected:
  // Getters and setters
  Eigen::MatrixXd get_parameters() const override;

  Eigen::MatrixXd get_parameters_lower_bounds() const override;

  Eigen::MatrixXd get_parameters_upper_bounds() const override;

  void set_parameters(const Eigen::MatrixXd& parameters) override;

  void flip() override;

  // Data members
  Eigen::MatrixXd parameters_;
  Eigen::MatrixXd parameters_lower_bounds_;
  Eigen::MatrixXd parameters_upper_bounds_;

  void fit(const Eigen::MatrixXd& data,
           std::string method,
           double,
           size_t,
           const Eigen::VectorXd& weights) override;

  // `fit()` over the parameters from `lower_bounds` up to the family's upper
  // bounds
  void fit_above(const Eigen::MatrixXd& data,
                 const std::string& method,
                 const Eigen::VectorXd& weights,
                 const Eigen::MatrixXd& lower_bounds);

  double get_npars() const override;

  void set_npars(const double& npars) override;

  // starting values, one per column, which a fit moves into the box; it
  // optimizes each and keeps the best
  virtual Eigen::MatrixXd get_start_parameters(const double tau) = 0;

  // the log density and, in one further column per parameter, its derivatives
  // with respect to the parameters, for one (1 x p) set of parameters
  virtual Eigen::MatrixXd logpdf_and_scores(const Eigen::MatrixXd& u,
                                            const Eigen::MatrixXd& parameters);

  // fallback derivative leaves: central finite differences of the value
  // leaves, so that every parametric family supports the derivative
  // interface; families with closed forms override these.
  Eigen::VectorXd pdf_deriv_raw(const Eigen::MatrixXd& u,
                                const Eigen::MatrixXd& parameters,
                                const std::string& deriv) override;

  Eigen::VectorXd pdf_deriv2_raw(const Eigen::MatrixXd& u,
                                 const Eigen::MatrixXd& parameters,
                                 const std::string& deriv) override;

  Eigen::VectorXd hfunc1_deriv_raw(const Eigen::MatrixXd& u,
                                   const Eigen::MatrixXd& parameters,
                                   const std::string& deriv) override;

  Eigen::VectorXd hfunc1_deriv2_raw(const Eigen::MatrixXd& u,
                                    const Eigen::MatrixXd& parameters,
                                    const std::string& deriv) override;

  Eigen::VectorXd hfunc2_deriv_raw(const Eigen::MatrixXd& u,
                                   const Eigen::MatrixXd& parameters,
                                   const std::string& deriv) override;

  Eigen::VectorXd hfunc2_deriv2_raw(const Eigen::MatrixXd& u,
                                    const Eigen::MatrixXd& parameters,
                                    const std::string& deriv) override;

private:
  Eigen::VectorXd fd_deriv(
    const std::function<Eigen::VectorXd(const Eigen::MatrixXd&,
                                        const Eigen::MatrixXd&)>& f,
    const Eigen::MatrixXd& u,
    const Eigen::MatrixXd& parameters,
    int comp);

  double fd_partial(const std::function<double(const Eigen::VectorXd&)>& f,
                    const Eigen::VectorXd& x,
                    double f0,
                    Eigen::Index k,
                    const Eigen::VectorXd& lb,
                    const Eigen::VectorXd& ub);

  double winsorize_tau(double tau) const;

  void check_parameters(const Eigen::MatrixXd& parameters);

  void check_parameters_size(const Eigen::MatrixXd& parameters);

  void check_parameters_upper(const Eigen::MatrixXd& parameters);

  void check_parameters_lower(const Eigen::MatrixXd& parameters);

  void check_fit_method(const std::string& method);
};
}

#include <vinecopulib/bicop/implementation/parametric.ipp>

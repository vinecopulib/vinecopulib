// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <Eigen/Dense>
#include <functional>

namespace vinecopulib {

//! @brief Utilities for numerical optimization.
//!
//! A small box-constrained maximizer used for parametric maximum likelihood:
//! Brent's derivative-free search for one free parameter, and a projected
//! quasi-Newton method (BFGS) for more.
namespace tools_optimization {

//! @brief Controls for the optimizer.
struct Controls
{
  size_t maxeval = 1000; //!< maximal number of objective evaluations per run
  //! convergence: max-norm of the projected gradient, with each finite box
  //! scaled to the unit interval
  double gtol = 1e-6;
};

//! @brief Why the optimizer stopped.
enum class Status
{
  converged,       //!< the convergence criterion is met
  stalled,         //!< no acceptable step, although the criterion is not met
  max_evaluations, //!< the evaluation budget is exhausted
  nonfinite        //!< no finite value or gradient at the starting point
};

//! @brief The objective.
//!
//! Returns the value `f(theta)`. If `grad` has non-zero size on entry (equal
//! to `theta`), it must be filled with the gradient `df/dtheta`; the optimizer
//! passes an empty `grad` when only the value is needed. A non-finite value,
//! or an exception, marks `theta` as infeasible.
using Objective =
  std::function<double(const Eigen::VectorXd& theta, Eigen::VectorXd& grad)>;

//! @brief A box-constrained maximizer.
class Optimizer
{
public:
  Optimizer() = default;

  explicit Optimizer(Controls controls);

  //! @brief maximizes `objective` over the box `[lower_bounds, upper_bounds]`.
  //!
  //! Coordinates whose two bounds coincide are held fixed.
  //!
  //! @param initial_parameters starting values.
  //! @param lower_bounds lower bounds (finite or `-inf`).
  //! @param upper_bounds upper bounds (finite or `+inf`).
  //! @param objective the objective (value and gradient), see Objective.
  //! @param hessian optional positive definite approximation of the Hessian
  //!   of `-objective` at the starting values, such as the outer product of
  //!   the scores of a log-likelihood; it scales the first quasi-Newton steps.
  //! @return the maximizing parameters.
  Eigen::VectorXd optimize(const Eigen::VectorXd& initial_parameters,
                           const Eigen::VectorXd& lower_bounds,
                           const Eigen::VectorXd& upper_bounds,
                           const Objective& objective,
                           const Eigen::MatrixXd& hessian = Eigen::MatrixXd());

  //! @brief the number of objective evaluations (cumulative over calls).
  size_t get_objective_calls() const;

  //! @brief the number of evaluations that included the gradient
  //! (cumulative over calls).
  size_t get_gradient_calls() const;

  //! @brief the objective value at the maximum found by the last call.
  double get_objective_max() const;

  //! @brief why the last call stopped.
  Status get_status() const;

private:
  void check_parameters_size(const Eigen::VectorXd& initial_parameters,
                             const Eigen::VectorXd& lower_bounds,
                             const Eigen::VectorXd& upper_bounds) const;

  double brent(double x0,
               double lower,
               double upper,
               const std::function<double(double)>& f);

  Eigen::VectorXd bfgs(const Eigen::VectorXd& initial_parameters,
                       const Eigen::VectorXd& lower_bounds,
                       const Eigen::VectorXd& upper_bounds,
                       const Objective& objective,
                       const Eigen::MatrixXd& hessian);

  Controls controls_{};
  size_t objective_calls_{ 0 };
  size_t gradient_calls_{ 0 };
  size_t run_calls_{ 0 };
  double objective_max_{ 0 };
  Status status_{ Status::converged };
};

} // namespace tools_optimization

} // namespace vinecopulib

#include <vinecopulib/misc/implementation/tools_optimization.ipp>

// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "gtest/gtest.h"
#include <cmath>
#include <limits>
#include <vinecopulib.hpp>
#include <vinecopulib/misc/tools_optimization.hpp>

namespace test_tools_optimization {

using namespace vinecopulib;
using namespace vinecopulib::tools_optimization;

const double inf = std::numeric_limits<double>::infinity();
const double nan = std::numeric_limits<double>::quiet_NaN();

//! maximizes f(x) = shift - (x - c)' A (x - c)
Objective
quadratic(const Eigen::MatrixXd& A, const Eigen::VectorXd& c, double shift = 0)
{
  return [A, c, shift](const Eigen::VectorXd& x, Eigen::VectorXd& grad) {
    if (grad.size() > 0)
      grad = -2.0 * A * (x - c);
    return shift - (x - c).dot(A * (x - c));
  };
}

Eigen::VectorXd
vec(std::initializer_list<double> values)
{
  Eigen::VectorXd x(values.size());
  Eigen::Index i = 0;
  for (double v : values)
    x(i++) = v;
  return x;
}

TEST(test_tools_optimization, constant_function_returns_start)
{
  Objective f = [](const Eigen::VectorXd&, Eigen::VectorXd& grad) {
    if (grad.size() > 0)
      grad.setZero();
    return 0.0;
  };
  Optimizer opt;
  auto res =
    opt.optimize(vec({ 0.2, -0.3 }), vec({ -1, -1 }), vec({ 1, 1 }), f);
  EXPECT_EQ(opt.get_status(), Status::converged);
  EXPECT_NEAR(opt.get_objective_max(), 0.0, 1e-10);
  EXPECT_NEAR(res(0), 0.2, 1e-12);
  EXPECT_NEAR(res(1), -0.3, 1e-12);
}

TEST(test_tools_optimization, quadratic_interior_optimum)
{
  for (int n : { 1, 2, 3 }) {
    Eigen::VectorXd c = Eigen::VectorXd::LinSpaced(n, -1.0, 2.0);
    Eigen::VectorXd lb = c.array() - 10.0;
    Eigen::VectorXd ub = c.array() + 10.0;
    Eigen::VectorXd x0 = c.array() + 1.5;

    Optimizer opt;
    auto res =
      opt.optimize(x0, lb, ub, quadratic(Eigen::MatrixXd::Identity(n, n), c));
    EXPECT_EQ(opt.get_status(), Status::converged);
    EXPECT_LT((res - c).cwiseAbs().maxCoeff(), 1e-5);
    EXPECT_NEAR(opt.get_objective_max(), 0.0, 1e-8);
  }
}

TEST(test_tools_optimization, one_dimensional_optima_on_bounds_are_exact)
{
  Optimizer opt;
  auto A = Eigen::MatrixXd::Identity(1, 1);
  auto upper =
    opt.optimize(vec({ 0 }), vec({ -1 }), vec({ 1 }), quadratic(A, vec({ 2 })));
  EXPECT_EQ(upper(0), 1.0);
  EXPECT_EQ(opt.get_objective_max(), -1.0);
  auto lower = opt.optimize(
    vec({ 0 }), vec({ -1 }), vec({ 1 }), quadratic(A, vec({ -2 })));
  EXPECT_EQ(lower(0), -1.0);
  EXPECT_EQ(opt.get_objective_max(), -1.0);
  EXPECT_EQ(opt.get_status(), Status::converged);
}

TEST(test_tools_optimization, one_dimensional_search_uses_the_start)
{
  // a handful of evaluations from a close start, wherever the optimum lies in
  // a wide interval, and at a bound
  auto A = Eigen::MatrixXd::Identity(1, 1);
  for (double c : { 0.3, 25.0, -5.0 }) {
    Optimizer opt;
    double x0 = std::max(0.0, c * 1.05);
    auto res = opt.optimize(
      vec({ x0 }), vec({ 0 }), vec({ 30 }), quadratic(A, vec({ c })));
    EXPECT_NEAR(res(0), std::max(c, 0.0), 1e-5);
    EXPECT_LE(opt.get_objective_calls(), 12u);
  }
}

TEST(test_tools_optimization, one_dimensional_singular_bound)
{
  // f(x) = log(1 - x) + 10 x on [0, 1] is maximized at 0.9 and -inf at x = 1
  Objective f = [](const Eigen::VectorXd& x, Eigen::VectorXd& grad) {
    if (grad.size() > 0)
      grad(0) = -1.0 / (1.0 - x(0)) + 10.0;
    return std::log(1.0 - x(0)) + 10.0 * x(0);
  };
  Optimizer opt;
  auto res = opt.optimize(vec({ 0.5 }), vec({ 0 }), vec({ 1 }), f);
  EXPECT_NEAR(res(0), 0.9, 1e-5);
  EXPECT_TRUE(std::isfinite(opt.get_objective_max()));
  EXPECT_EQ(opt.get_gradient_calls(), 0u);
}

TEST(test_tools_optimization, optima_on_face_edge_and_corner)
{
  Eigen::VectorXd lb = Eigen::VectorXd::Zero(3), ub = Eigen::VectorXd::Ones(3);
  Eigen::MatrixXd A = Eigen::MatrixXd::Identity(3, 3);
  std::vector<std::pair<Eigen::VectorXd, Eigen::VectorXd>> cases = {
    { vec({ 0.5, 0.5, 1.5 }), vec({ 0.5, 0.5, 1.0 }) },  // face
    { vec({ 0.5, -1.0, 2.0 }), vec({ 0.5, 0.0, 1.0 }) }, // edge
    { vec({ -1.0, 2.0, -3.0 }), vec({ 0.0, 1.0, 0.0 }) } // corner
  };
  for (const auto& c : cases) {
    Optimizer opt;
    auto res =
      opt.optimize(vec({ 0.3, 0.6, 0.2 }), lb, ub, quadratic(A, c.first));
    EXPECT_EQ(opt.get_status(), Status::converged);
    for (Eigen::Index k = 0; k < 3; ++k) {
      if (c.second(k) == 0.0 || c.second(k) == 1.0) {
        EXPECT_EQ(res(k), c.second(k)); // exactly on the bound
      } else {
        EXPECT_NEAR(res(k), c.second(k), 1e-6);
      }
    }
  }
}

TEST(test_tools_optimization, active_bound_shifts_coupled_parameter)
{
  // x2 = 1 is active; with x2 fixed there, the optimal x1 moves from 0.5 to
  // 0.5 - A12 (1 - 1.6) / A11 = 0.86
  Eigen::MatrixXd A(2, 2);
  A << 2.0, 1.2, 1.2, 1.0;
  Optimizer opt;
  auto res = opt.optimize(vec({ 0.1, 0.1 }),
                          vec({ 0, 0 }),
                          vec({ 1, 1 }),
                          quadratic(A, vec({ 0.5, 1.6 })));
  EXPECT_EQ(opt.get_status(), Status::converged);
  EXPECT_EQ(res(1), 1.0);
  EXPECT_NEAR(res(0), 0.86, 1e-6);
}

TEST(test_tools_optimization, parameters_reach_and_leave_bounds)
{
  Eigen::VectorXd lb = vec({ 0, 0 }), ub = vec({ 1, 1 });
  Eigen::MatrixXd I = Eigen::MatrixXd::Identity(2, 2);

  // start on bounds, interior optimum
  Optimizer opt;
  auto res =
    opt.optimize(vec({ 0, 1 }), lb, ub, quadratic(I, vec({ 0.3, 0.7 })));
  EXPECT_EQ(opt.get_status(), Status::converged);
  EXPECT_LT((res - vec({ 0.3, 0.7 })).cwiseAbs().maxCoeff(), 1e-6);

  // start on one corner, optimum on the opposite one
  res = opt.optimize(vec({ 0, 1 }), lb, ub, quadratic(I, vec({ 2, -1 })));
  EXPECT_EQ(res(0), 1.0);
  EXPECT_EQ(res(1), 0.0);

  // x1 starts on its lower bound with the gradient pointing out of the box,
  // and has to leave it once x2 has moved: the optimum is interior
  Eigen::MatrixXd A(2, 2);
  A << 1.0, -0.9, -0.9, 1.0;
  res = opt.optimize(vec({ 0, 0 }), lb, ub, quadratic(A, vec({ 0.2, 0.9 })));
  EXPECT_EQ(opt.get_status(), Status::converged);
  EXPECT_LT((res - vec({ 0.2, 0.9 })).cwiseAbs().maxCoeff(), 1e-6);
}

TEST(test_tools_optimization, poorly_scaled_problems)
{
  // condition number 1e6, rotated
  double a = std::acos(-1.0) / 6;
  Eigen::MatrixXd R(2, 2);
  R << std::cos(a), -std::sin(a), std::sin(a), std::cos(a);
  Eigen::MatrixXd A = R * vec({ 1.0, 1e6 }).asDiagonal() * R.transpose();
  Optimizer opt;
  auto res = opt.optimize(vec({ 8, -9 }),
                          vec({ -10, -10 }),
                          vec({ 10, 10 }),
                          quadratic(A, vec({ 1, 2 })));
  EXPECT_EQ(opt.get_status(), Status::converged);
  EXPECT_LT((res - vec({ 1, 2 })).cwiseAbs().maxCoeff(), 1e-5);

  // very different interval widths, badly scaled in either parameterization
  for (double curv : { 1e-6, 1.0 }) {
    Eigen::MatrixXd D = vec({ 1.0, curv }).asDiagonal();
    res = opt.optimize(vec({ 0.9, 2 }),
                       vec({ 0, 1 }),
                       vec({ 1, 1000 }),
                       quadratic(D, vec({ 0.3, 700 })));
    EXPECT_EQ(opt.get_status(), Status::converged);
    EXPECT_NEAR(res(0), 0.3, 1e-6);
    EXPECT_NEAR(res(1), 700, 1e-3);
  }
}

TEST(test_tools_optimization, initial_hessian_scales_the_first_steps)
{
  // badly scaled and correlated: with the exact Hessian of -f, the first
  // quasi-Newton step lands on the optimum
  Eigen::MatrixXd A(2, 2);
  A << 1.0, 0.9, 0.9, 1.0;
  Eigen::MatrixXd D = vec({ 1.0, 100.0 }).asDiagonal();
  A = D * A * D;
  Eigen::VectorXd c = vec({ 0.3, 0.007 });
  Optimizer with, without;
  auto res = with.optimize(
    vec({ 0.9, 0.001 }), vec({ 0, 0 }), vec({ 1, 1 }), quadratic(A, c), 2 * A);
  without.optimize(
    vec({ 0.9, 0.001 }), vec({ 0, 0 }), vec({ 1, 1 }), quadratic(A, c));
  EXPECT_EQ(with.get_status(), Status::converged);
  EXPECT_LT((res - c).cwiseAbs().maxCoeff(), 1e-6);
  EXPECT_LE(with.get_objective_calls(), 3u);
  EXPECT_LT(with.get_objective_calls(), without.get_objective_calls());

  // an indefinite matrix is ignored
  Optimizer ignored;
  res = ignored.optimize(
    vec({ 0.9, 0.001 }), vec({ 0, 0 }), vec({ 1, 1 }), quadratic(A, c), -A);
  EXPECT_LT((res - c).cwiseAbs().maxCoeff(), 1e-6);
  EXPECT_EQ(ignored.get_objective_calls(), without.get_objective_calls());
}

TEST(test_tools_optimization, rosenbrock)
{
  Objective f = [](const Eigen::VectorXd& p, Eigen::VectorXd& grad) {
    double x = p(0), y = p(1);
    double val = -(100.0 * (y - x * x) * (y - x * x) + (1.0 - x) * (1.0 - x));
    if (grad.size() > 0) {
      grad(0) = 400.0 * x * (y - x * x) + 2.0 * (1.0 - x);
      grad(1) = -200.0 * (y - x * x);
    }
    return val;
  };
  Optimizer opt;
  auto res = opt.optimize(vec({ -1.2, 1 }), vec({ -5, -5 }), vec({ 5, 5 }), f);
  EXPECT_EQ(opt.get_status(), Status::converged);
  EXPECT_NEAR(res(0), 1.0, 1e-4);
  EXPECT_NEAR(res(1), 1.0, 1e-4);
}

TEST(test_tools_optimization, invariant_to_additive_constants)
{
  Eigen::MatrixXd A(2, 2);
  A << 2.0, 1.2, 1.2, 1.0;
  Eigen::VectorXd c = vec({ 0.4, 0.3 });
  Optimizer opt0, opt1;
  auto res0 = opt0.optimize(
    vec({ 0.9, 0.1 }), vec({ 0, 0 }), vec({ 1, 1 }), quadratic(A, c));
  auto res1 = opt1.optimize(
    vec({ 0.9, 0.1 }), vec({ 0, 0 }), vec({ 1, 1 }), quadratic(A, c, 1e3));
  EXPECT_EQ(opt0.get_status(), Status::converged);
  EXPECT_EQ(opt1.get_status(), Status::converged);
  EXPECT_EQ(opt0.get_objective_calls(), opt1.get_objective_calls());
  EXPECT_LT((res0 - res1).cwiseAbs().maxCoeff(), 1e-10);
}

TEST(test_tools_optimization, fixed_and_infinite_bounds)
{
  Eigen::MatrixXd I = Eigen::MatrixXd::Identity(3, 3);
  Eigen::VectorXd c = vec({ 1, -2, 3 });
  Optimizer opt;

  // one fixed coordinate: the other two are optimized
  auto res = opt.optimize(vec({ 0, 0, 0.5 }),
                          vec({ -5, -5, 0.5 }),
                          vec({ 5, 5, 0.5 }),
                          quadratic(I, c));
  EXPECT_EQ(res(2), 0.5);
  EXPECT_NEAR(res(0), 1.0, 1e-6);
  EXPECT_NEAR(res(1), -2.0, 1e-6);

  // two fixed coordinates: one-dimensional, value-only search
  size_t grads = opt.get_gradient_calls();
  res = opt.optimize(vec({ 0, 0, 0.5 }),
                     vec({ 0, -5, 0.5 }),
                     vec({ 0, 5, 0.5 }),
                     quadratic(I, c));
  EXPECT_EQ(res(0), 0.0);
  EXPECT_EQ(res(2), 0.5);
  EXPECT_NEAR(res(1), -2.0, 1e-5);
  EXPECT_EQ(opt.get_gradient_calls(), grads);

  // infinite and one-sided bounds
  res = opt.optimize(vec({ 0, 0, 0 }),
                     vec({ -inf, -inf, 4 }),
                     vec({ inf, 0, inf }),
                     quadratic(I, c));
  EXPECT_EQ(opt.get_status(), Status::converged);
  EXPECT_NEAR(res(0), 1.0, 1e-6);
  EXPECT_NEAR(res(1), -2.0, 1e-6);
  EXPECT_EQ(res(2), 4.0);
}

TEST(test_tools_optimization, infeasible_points_are_never_returned)
{
  // the maximizer (1, 1) of the quadratic lies where the objective is NaN
  Objective q = quadratic(Eigen::MatrixXd::Identity(2, 2), vec({ 1, 1 }));
  Objective f = [&q](const Eigen::VectorXd& x, Eigen::VectorXd& grad) {
    return (x(0) + x(1) > 1.5) ? nan : q(x, grad);
  };
  Optimizer opt;
  auto res = opt.optimize(vec({ 0.1, 0.2 }), vec({ 0, 0 }), vec({ 1, 1 }), f);
  EXPECT_LE(res(0) + res(1), 1.5);
  EXPECT_GT(res(0) + res(1), 1.4);
  EXPECT_TRUE(std::isfinite(opt.get_objective_max()));

  // an infeasible start
  res = opt.optimize(vec({ 1, 1 }), vec({ 0, 0 }), vec({ 1, 1 }), f);
  EXPECT_EQ(opt.get_status(), Status::nonfinite);
  EXPECT_EQ(opt.get_objective_max(), -inf);
}

TEST(test_tools_optimization, nonfinite_gradients_are_rejected)
{
  // finite values everywhere, but no gradient in a band the path crosses
  Objective q = quadratic(Eigen::MatrixXd::Identity(2, 2), vec({ 0.5, 0.5 }));
  bool returned_in_band = false;
  Objective f = [&](const Eigen::VectorXd& x, Eigen::VectorXd& grad) {
    double val = q(x, grad);
    if (grad.size() > 0 && x(0) > 0.12 && x(0) < 0.18)
      grad(0) = nan;
    return val;
  };
  Optimizer opt;
  auto res = opt.optimize(vec({ 0.05, 0.05 }), vec({ 0, 0 }), vec({ 1, 1 }), f);
  returned_in_band = res(0) > 0.12 && res(0) < 0.18;
  EXPECT_FALSE(returned_in_band);
  EXPECT_LT((res - vec({ 0.5, 0.5 })).cwiseAbs().maxCoeff(), 1e-5);

  // a non-finite gradient at the start
  res = opt.optimize(vec({ 0.15, 0.05 }), vec({ 0, 0 }), vec({ 1, 1 }), f);
  EXPECT_EQ(opt.get_status(), Status::nonfinite);
}

TEST(test_tools_optimization, wrong_gradient_stalls_without_loss)
{
  // the gradient points the wrong way: no direction gives a decrease
  Objective q = quadratic(Eigen::MatrixXd::Identity(2, 2), vec({ 0.5, 0.5 }));
  Objective f = [&q](const Eigen::VectorXd& x, Eigen::VectorXd& grad) {
    double val = q(x, grad);
    grad = -grad;
    return val;
  };
  Eigen::VectorXd x0 = vec({ 0.2, 0.7 });
  Eigen::VectorXd no_grad;
  Optimizer opt;
  auto res = opt.optimize(x0, vec({ 0, 0 }), vec({ 1, 1 }), f);
  EXPECT_EQ(opt.get_status(), Status::stalled);
  EXPECT_GE(opt.get_objective_max(), q(x0, no_grad));
  EXPECT_EQ(res, x0);
}

// At a cusp on the bound, the gradient is so large that no step decreases the
// objective by a fraction of what it predicts.
TEST(test_tools_optimization, leaves_a_cusp_on_a_bound)
{
  Objective f = [](const Eigen::VectorXd& x, Eigen::VectorXd& grad) {
    const double r = 1.0 - x(0) + 1e-20;
    if (grad.size() > 0) {
      grad(0) = 2.0 / x(0) - 1.0 / r;
      grad(1) = -2.0 * (x(1) - 0.3);
    }
    return 2.0 * std::log(x(0)) + std::log(r) - std::pow(x(1) - 0.3, 2);
  };
  Optimizer opt;
  auto res = opt.optimize(vec({ 1.0, 0.9 }), vec({ 0.1, 0 }), vec({ 1, 1 }), f);
  EXPECT_EQ(opt.get_status(), Status::converged);
  EXPECT_NEAR(res(0), 2.0 / 3.0, 1e-5);
  EXPECT_NEAR(res(1), 0.3, 1e-5);
  EXPECT_LT(opt.get_objective_calls(), 60u);
}

// A gradient that is not small where the objective is flat up to rounding
TEST(test_tools_optimization, stops_when_steps_change_nothing)
{
  Objective f = [](const Eigen::VectorXd& x, Eigen::VectorXd& grad) {
    if (grad.size() > 0) {
      for (Eigen::Index k = 0; k < x.size(); ++k) {
        grad(k) = (x(k) < 0.5) ? 1e-5 : -1e-5;
      }
    }
    return 1e10;
  };
  Optimizer opt;
  opt.optimize(vec({ 0.2, 0.3 }), vec({ 0, 0 }), vec({ 1, 1 }), f);
  EXPECT_EQ(opt.get_status(), Status::stalled);
  EXPECT_LT(opt.get_objective_calls(), 10u);
}

TEST(test_tools_optimization, size_checks_throw)
{
  // `noexcept` keeps -Wnoexcept quiet: the throw under test comes from
  // `optimize`, not from the objective.
  Objective f = [](const Eigen::VectorXd&, Eigen::VectorXd&) noexcept {
    return 0.0;
  };
  Optimizer opt;
  EXPECT_ANY_THROW(opt.optimize(vec({ 0, 0 }), vec({ -1, -1 }), vec({ 1 }), f));
  EXPECT_ANY_THROW(
    opt.optimize(vec({ 0, 0 }), vec({ 1, -1 }), vec({ -1, 1 }), f));
}

} // namespace test_tools_optimization

// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <string>
#include <vector>
#include <vinecopulib.hpp>

//! Samples and fits for the tests of the `tll` family.
namespace test_tll {
using namespace vinecopulib;

const std::vector<std::string> methods = { "constant", "linear", "quadratic" };

inline Eigen::MatrixXd
sample(BicopFamily family, double parameter, size_t n, int seed, int rot = 0)
{
  return Bicop(family, rot, Eigen::MatrixXd::Constant(1, 1, parameter))
    .simulate(n, false, { seed });
}

//! The `(u, u^-)` layout with the variables on equally wide atoms; with zero
//! levels, a variable stays continuous.
inline Eigen::MatrixXd
discretize(const Eigen::MatrixXd& u, int levels1, int levels2)
{
  Eigen::MatrixXd out(u.rows(), 4);
  out << u, u;
  for (int j : { 0, 1 }) {
    const double levels = (j == 0) ? levels1 : levels2;
    if (levels > 0) {
      out.col(j) = (u.col(j).array() * levels).ceil() / levels;
      out.col(j + 2) = (u.col(j).array() * levels).floor() / levels;
    }
  }
  return out;
}

//! `{ "d", "c" }` and so on: discrete is what has a left limit of its own.
inline std::vector<std::string>
var_types(const Eigen::MatrixXd& u)
{
  std::vector<std::string> types = { "c", "c" };
  for (int j = 0; (j < 2) && (u.cols() == 4); ++j) {
    types[j] = (u.col(j) != u.col(j + 2)) ? "d" : "c";
  }
  return types;
}

//! The pair with its variables swapped.
inline Eigen::MatrixXd
swap_pair(const Eigen::MatrixXd& u)
{
  Eigen::MatrixXd out = u;
  for (Eigen::Index j = 0; j < u.cols(); j += 2) {
    out.col(j).swap(out.col(j + 1));
  }
  return out;
}

inline Bicop
fit_tll(const Eigen::MatrixXd& u,
        const std::string& method = "constant",
        double mult = 1.0,
        const Eigen::VectorXd& weights = Eigen::VectorXd(),
        size_t grid_size = 30)
{
  FitControlsBicop controls({ BicopFamily::tll });
  controls.set_nonparametric_method(method);
  controls.set_nonparametric_mult(mult);
  controls.set_nonparametric_grid_size(grid_size);
  controls.set_weights(weights);
  Bicop tll(BicopFamily::tll);
  tll.set_var_types(var_types(u));
  tll.fit(u, controls);
  return tll;
}

//! The grid points of a fit, equally spaced on the normal scale.
inline Eigen::VectorXd
grid_points(Eigen::Index m)
{
  Eigen::VectorXd g = tools_stats::pnorm(
    Eigen::VectorXd(Eigen::VectorXd::LinSpaced(m, -3.25, 3.25)));
  g(0) = 0.0;
  g(m - 1) = 1.0;
  return g;
}

//! The largest distance from one of the integrals over the lines of a grid,
//! which is linear between its points `g`.
inline double
margin_error(const Eigen::VectorXd& g, const Eigen::MatrixXd& values)
{
  const Eigen::Index m = g.size();
  Eigen::VectorXd w = Eigen::VectorXd::Zero(m);
  w.head(m - 1) += 0.5 * (g.tail(m - 1) - g.head(m - 1));
  w.tail(m - 1) += 0.5 * (g.tail(m - 1) - g.head(m - 1));
  return std::max(((values * w).array() - 1.0).abs().maxCoeff(),
                  ((values.transpose() * w).array() - 1.0).abs().maxCoeff());
}

} // namespace test_tll

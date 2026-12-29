// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "include/tll_test.hpp"
#include "gtest/gtest.h"
#include <cmath>
#include <string>
#include <utility>
#include <vector>
#include <vinecopulib/misc/tools_interpolation.hpp>

namespace test_tools_interpolation {
using namespace test_tll;
using tools_interpolation::InterpolationGrid;

namespace {

//! `exp(-concentration * |g_i - g_j|)`, tilted off uniform margins.
Eigen::MatrixXd
concentrated_surface(const Eigen::VectorXd& g,
                     double concentration,
                     double tilt)
{
  return Eigen::MatrixXd::NullaryExpr(
    g.size(), g.size(), [&](Eigen::Index i, Eigen::Index j) {
      return std::exp(-concentration * std::abs(g(i) - g(j))) + tilt * g(i);
    });
}

//! A grid whose margins are deliberately not uniform: the integrals may not
//! rely on it.
InterpolationGrid
skewed_grid(int m = 30)
{
  const Eigen::VectorXd g = Eigen::VectorXd::LinSpaced(m, 0.0, 1.0);
  return InterpolationGrid(
    g, concentrated_surface(g, 3.0, 0.2).array() + 0.5, 0);
}

} // namespace

// Both margins of a normalized grid are uniform, and a grid and its transpose
// normalize to transposes of each other, bit for bit.
TEST(tools_interpolation, normalized_margins_are_uniform)
{
  std::vector<Eigen::MatrixXd> grids;
  for (int m : { 10, 30 }) {
    const Eigen::VectorXd g = Eigen::VectorXd::LinSpaced(m, 0.0, 1.0);
    for (double concentration : { 1.0, 5.0, 40.0, 200.0, 400.0 }) {
      const Eigen::MatrixXd v = concentrated_surface(g, concentration, 0.3);
      grids.push_back(v);
      // almost no mass in a corner that covers more than half of each margin
      grids.push_back(v);
      grids.back().bottomRightCorner(m / 2 + 1, m / 2 + 1) *= 1e-30;
      // zeros divide the grid into two blocks
      for (int size : { 1, m / 2 }) {
        grids.push_back(v);
        grids.back().topRightCorner(size, m - size).setZero();
        grids.back().bottomLeftCorner(m - size, size).setZero();
      }
    }
  }
  // entries that differ by a factor of 1e30 or more
  Eigen::MatrixXd u = tools_stats::simulate_uniform(100, 1, false, { 180 });
  u.resize(10, 10);
  for (double low : { 1e-30, 1e-40 }) {
    grids.emplace_back((u.array() < 0.3).select(1.0, u * 0.0).array() + low);
  }
  for (size_t k = 0; k < grids.size(); ++k) {
    const Eigen::VectorXd points =
      Eigen::VectorXd::LinSpaced(grids[k].rows(), 0.0, 1.0);
    const Eigen::MatrixXd values =
      InterpolationGrid(points, grids[k]).get_values();
    EXPECT_LT(margin_error(points, values), 1e-13) << k;
    EXPECT_EQ(
      InterpolationGrid(points, grids[k].transpose()).get_values().transpose(),
      values)
      << k;
  }
  // a line of zeros has no uniform margin, and the others stay finite
  grids[0].row(3).setZero();
  EXPECT_TRUE(
    InterpolationGrid(Eigen::VectorXd::LinSpaced(10, 0.0, 1.0), grids[0])
      .get_values()
      .allFinite());
}

// The masses of a partition add up to that of the whole, however fine it is.
TEST(tools_interpolation, masses_add_up_over_a_partition)
{
  const auto grid = skewed_grid();
  for (int k : { 1, 5, 16, 128, 1000 }) {
    const auto at = [k](int i) { return static_cast<double>(i) / k; };
    for (double b : { 0.125, 0.875, 1.0 }) {
      for (double a : { b - 1.0 / 8, b - 1.0 / 512 }) {
        double rows = 0.0, cols = 0.0;
        for (int i = 0; i < k; ++i) {
          rows += grid.rect_mass(at(i), at(i + 1), a, b);
          cols += grid.rect_mass(a, b, at(i), at(i + 1));
        }
        EXPECT_NEAR(rows / grid.rect_mass(0.0, 1.0, a, b), 1.0, 1e-14) << k;
        EXPECT_NEAR(cols / grid.rect_mass(a, b, 0.0, 1.0), 1.0, 1e-14) << k;
      }
    }
    for (size_t cond_var : { 1u, 2u }) {
      for (double given : { 0.02, 0.5, 0.97 }) {
        double total = 0.0;
        for (int i = 0; i < k; ++i) {
          total += grid.cond_interval_mass(given, at(i), at(i + 1), cond_var);
        }
        EXPECT_NEAR(total, 1.0, 1e-14)
          << cond_var << ", " << given << ", " << k;
      }
    }
  }
}

// The mass of a narrow interval is not a difference of integrals, so it is
// exact within a cell and across a grid point: its halves add up to it.
TEST(tools_interpolation, narrow_intervals_are_exact)
{
  const auto grid = skewed_grid(17); // grid points at k / 16
  for (size_t cond_var : { 1u, 2u }) {
    const auto mass = [&](double lo, double hi) {
      return grid.cond_interval_mass(0.4, lo, hi, cond_var);
    };
    for (double w : { 1e-2, 1e-5, 1e-9 }) {
      for (double lo : { 0.51, 0.5 - w / 2 }) {
        const double halves = mass(lo, lo + w / 2) + mass(lo + w / 2, lo + w);
        EXPECT_GT(halves, 0.0);
        EXPECT_NEAR(mass(lo, lo + w) / halves, 1.0, 1e-12) << w << ", " << lo;
      }
    }
  }
}

// Rotating the data moves a left limit past its own value, so bounds come in
// either order. Those outside the unit interval are clipped to it.
TEST(tools_interpolation, masses_orient_and_clip_their_bounds)
{
  const auto grid = skewed_grid();
  const double p = grid.rect_mass(0.2, 0.35, 0.6, 0.9);
  EXPECT_GT(p, 0.0);
  EXPECT_EQ(grid.rect_mass(0.35, 0.2, 0.6, 0.9), p);
  EXPECT_EQ(grid.rect_mass(0.2, 0.35, 0.9, 0.6), p);
  EXPECT_EQ(grid.rect_mass(0.3, 0.3, 0.6, 0.9), 0.0);
  EXPECT_EQ(grid.rect_mass(0.2, 0.35, 0.7, 0.7), 0.0);
  for (size_t cond_var : { 1u, 2u }) {
    const auto mass = [&](double lo, double hi) {
      return grid.cond_interval_mass(0.4, lo, hi, cond_var);
    };
    EXPECT_GT(mass(0.2, 0.35), 0.0);
    EXPECT_EQ(mass(0.35, 0.2), mass(0.2, 0.35));
    EXPECT_EQ(mass(0.3, 0.3), 0.0);
    EXPECT_EQ(mass(1.0, 1.0), 0.0);
    EXPECT_EQ(mass(-0.5, 0.25), mass(0.0, 0.25));
    EXPECT_EQ(mass(0.75, 1.5), mass(0.75, 1.0));
  }
}

// The mass of a rectangle is the difference of the distribution function at its
// corners. A grid and its transpose give the same ones, bit for bit.
TEST(tools_interpolation, rect_mass_belongs_to_the_distribution_function)
{
  auto grid = skewed_grid();
  auto flipped = grid;
  flipped.flip();
  for (double a1 : { 0.0, 0.1, 0.4 }) {
    for (double a2 : { 0.0, 0.1, 0.55 }) {
      for (double width : { 0.4, 1.0 / 512 }) {
        const double b1 = a1 + width, b2 = a2 + width;
        Eigen::MatrixXd corners(4, 2);
        corners << b1, b2, a1, a2, a1, b2, b1, a2;
        const Eigen::Vector4d c = grid.integrate_2d(corners);
        const double mass = grid.rect_mass(a1, b1, a2, b2);
        EXPECT_NEAR(mass, c(0) + c(1) - c(2) - c(3), 2e-10) << a1 << ", " << a2;
        EXPECT_EQ(flipped.rect_mass(a2, b2, a1, b1), mass);
        EXPECT_EQ(flipped.integrate_2d(corners.rowwise().reverse()), c);
      }
    }
  }
}

// On and between the nodes of an unequally spaced grid, with a density that
// vanishes on whole cells: the cdf is the mass over `[0, u]`, and the quantile
// is the smallest point at which the cdf reaches the level.
TEST(tools_interpolation, conditional_quantiles_invert_the_cdf)
{
  const Eigen::VectorXd g = grid_points(30);
  Eigen::MatrixXd v = concentrated_surface(g, 20.0, 1e-3);
  v.topRightCorner(15, 15).setZero();
  v.bottomLeftCorner(15, 15).setZero();
  Eigen::VectorXd points(59);
  points << g, 0.5 * (g.head(29) + g.tail(29));
  const Eigen::VectorXd levels = Eigen::VectorXd::LinSpaced(59, 0.001, 0.999);
  for (InterpolationGrid grid : { InterpolationGrid(g, v), skewed_grid() }) {
    for (size_t cond_var : { 1u, 2u }) {
      for (const double given : points) {
        Eigen::MatrixXd u = Eigen::MatrixXd::Constant(59, 2, given);
        const auto cdf = [&](const Eigen::VectorXd& at) {
          u.col(2 - cond_var) = at;
          return Eigen::VectorXd(grid.integrate_1d(u, cond_var));
        };
        const Eigen::VectorXd p = cdf(points);
        u.col(2 - cond_var) = levels;
        const Eigen::VectorXd q = grid.inverse_integrate_1d(u, cond_var);
        const Eigen::VectorXd at = cdf(q);
        const Eigen::VectorXd before = cdf(q.array() - 1e-6);
        for (Eigen::Index k = 0; k < 59; ++k) {
          const double mass =
            grid.cond_interval_mass(given, 0.0, points(k), cond_var);
          EXPECT_NEAR(p(k), std::min(std::max(mass, 1e-10), 1 - 1e-10), 1e-14)
            << cond_var << ", " << given << ", " << points(k);
          EXPECT_NEAR(at(k), levels(k), 1e-12) << given << ", " << levels(k);
          EXPECT_LT(before(k), levels(k)) << given << ", " << levels(k);
        }
      }
    }
  }

  // on a flat part of the cdf, and on a line without any mass
  Eigen::MatrixXd flat = Eigen::MatrixXd::Ones(9, 9);
  flat.middleCols(3, 3).setZero();
  flat.topRows(2).setZero();
  InterpolationGrid grid(Eigen::VectorXd::LinSpaced(9, 0.0, 1.0), flat, 0);
  Eigen::MatrixXd u(2, 2);
  u << 0.6, 0.5, 0.0, 0.5;
  EXPECT_EQ(grid.inverse_integrate_1d(u, 1), Eigen::Vector2d(0.375, 0.0));
}
} // namespace test_tools_interpolation

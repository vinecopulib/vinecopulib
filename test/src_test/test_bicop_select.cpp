// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "gtest/gtest.h"
#include <cmath>
#include <limits>
#include <vector>
#include <vinecopulib.hpp>
#include <vinecopulib/bicop/tools_select.hpp>

namespace test_bicop_select {
using namespace vinecopulib;

TEST(bicop_select, works_in_parallel)
{
  Bicop cop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, -0.5));
  auto u = cop.simulate(15, false, { 1 });
  Bicop fit1, fit2;
  fit1.select(u);
  FitControlsBicop controls;
  controls.set_num_threads(2);
  fit2.select(u, controls);
  EXPECT_EQ(fit1.get_family(), fit2.get_family());
  EXPECT_EQ(fit1.get_parameters(), fit2.get_parameters());
}

TEST(bicop_select, allows_all_selcrits)
{
  Bicop cop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, -0.5));
  auto u = cop.simulate(15, false, { 1 });
  FitControlsBicop controls;
  controls.set_selection_criterion("loglik");
  cop.select(u, controls);
  controls.set_selection_criterion("aic");
  cop.select(u, controls);
  controls.set_selection_criterion("bic");
  cop.select(u, controls);
  controls.set_selection_criterion("mbic");
  cop.select(u, controls);
  controls.set_selection_criterion("mbicv");
  cop.select(u, controls);
}

TEST(bicop_select, allow_rotations_works)
{
  Bicop cop(BicopFamily::clayton, 180, Eigen::VectorXd::Constant(1, 5));
  auto u = cop.simulate(static_cast<size_t>(5e3), false, { 1 });
  FitControlsBicop controls;
  controls.set_family_set({ BicopFamily::clayton });
  cop.select(u, controls);
  EXPECT_EQ(cop.get_rotation(), 180);
  controls.set_allow_rotations(false);
  cop.select(u, controls);
  EXPECT_EQ(cop.get_rotation(), 0);
}

TEST(bicop_select, fit_stats_are_correct)
{
  Bicop cop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, -0.5));
  auto u = cop.simulate(15, false, { 1 });
  cop.select(u);
  EXPECT_EQ(cop.get_nobs(), 15);
  EXPECT_NEAR(cop.get_loglik(), cop.loglik(u), 1e-10);
  EXPECT_NEAR(cop.get_loglik(), cop.loglik(), 1e-10);
  EXPECT_NEAR(cop.get_aic(), cop.aic(u), 1e-10);
  EXPECT_NEAR(cop.get_aic(), cop.aic(), 1e-10);
  EXPECT_NEAR(cop.get_bic(), cop.bic(u), 1e-10);
  EXPECT_NEAR(cop.get_bic(), cop.bic(), 1e-10);
  EXPECT_NEAR(cop.get_mbic(), cop.mbic(u), 1e-10);
  EXPECT_NEAR(cop.get_mbic(), cop.mbic(), 1e-10);
}

TEST(bicop_select, mbic_and_bic_agree_on_sample_size_with_nans)
{
  Bicop cop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, -0.5));
  auto u = cop.simulate(30, false, { 1 });
  cop.select(u);

  // Append rows containing NaN; both criteria must count complete cases only,
  // so appending incomplete observations must not change either penalty.
  Eigen::MatrixXd u_nan(u.rows() + 3, 2);
  u_nan << u,
    Eigen::MatrixXd::Constant(3, 2, std::numeric_limits<double>::quiet_NaN());

  EXPECT_NEAR(cop.bic(u_nan), cop.bic(u), 1e-10);
  EXPECT_NEAR(cop.mbic(u_nan), cop.mbic(u), 1e-10);
}

// Pearson correlation of the normal scores of the rows of `u` in the quadrant
// selected by `in_quadrant`, computed directly with wdm.
template<typename Predicate>
double
quadrant_correlation(const Eigen::MatrixXd& u,
                     const Eigen::VectorXd& weights,
                     Predicate in_quadrant)
{
  Eigen::MatrixXd x = tools_stats::qnorm(u);
  std::vector<Eigen::Index> rows;
  for (Eigen::Index i = 0; i < x.rows(); ++i) {
    if (in_quadrant(x(i, 0), x(i, 1))) {
      rows.push_back(i);
    }
  }
  const auto m = static_cast<Eigen::Index>(rows.size());
  Eigen::MatrixXd z(m, 2);
  Eigen::VectorXd w(weights.size() > 0 ? m : 0);
  for (Eigen::Index k = 0; k < m; ++k) {
    z.row(k) = x.row(rows[static_cast<size_t>(k)]);
    if (weights.size() > 0) {
      w(k) = weights(rows[static_cast<size_t>(k)]);
    }
  }
  return wdm::wdm(z, "cor", w)(0, 1);
}

TEST(bicop_select, preselection_uses_every_observation_of_a_quadrant)
{
  Bicop cop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2));
  auto u = cop.simulate(200, false, { 1 });
  auto upper = [](double x, double y) { return (x > 0) && (y > 0); };
  auto lower = [](double x, double y) { return (x < 0) && (y < 0); };

  auto c = tools_select::get_c1c2(u, 0.5, Eigen::VectorXd());
  EXPECT_DOUBLE_EQ(c[0], quadrant_correlation(u, Eigen::VectorXd(), upper));
  EXPECT_DOUBLE_EQ(c[1], quadrant_correlation(u, Eigen::VectorXd(), lower));

  // Each row carries its own weight.
  Eigen::VectorXd w(u.rows());
  for (Eigen::Index i = 0; i < w.size(); ++i) {
    w(i) = 1.0 + static_cast<double>(i % 3);
  }
  c = tools_select::get_c1c2(u, 0.5, w);
  EXPECT_DOUBLE_EQ(c[0], quadrant_correlation(u, w, upper));
  EXPECT_DOUBLE_EQ(c[1], quadrant_correlation(u, w, lower));

  // Integer weights act as repeated observations.
  Eigen::MatrixXd u_rep(static_cast<Eigen::Index>(w.sum()), 2);
  Eigen::Index k = 0;
  for (Eigen::Index i = 0; i < u.rows(); ++i) {
    for (int r = 0; r < static_cast<int>(w(i)); ++r) {
      u_rep.row(k++) = u.row(i);
    }
  }
  auto c_rep = tools_select::get_c1c2(u_rep, 0.5, Eigen::VectorXd());
  EXPECT_NEAR(c[0], c_rep[0], 1e-12);
  EXPECT_NEAR(c[1], c_rep[1], 1e-12);
}

TEST(bicop_select, preselection_counts_the_median_in_the_adjoining_quadrants)
{
  // three levels, the middle one at the median
  Bicop cop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2));
  const Eigen::MatrixXd z = cop.simulate(300, false, { 1 });
  const Eigen::MatrixXd u =
    0.2 + 0.3 * (3 * z.array()).floor().cwiseMin(2.0).cwiseMax(0.0);
  ASSERT_GT((u.array() == 0.5).count(), 0);
  auto upper = [](double x, double y) { return (x >= 0) && (y >= 0); };
  auto lower = [](double x, double y) { return (x <= 0) && (y <= 0); };
  const Eigen::VectorXd none;
  const auto c = tools_select::get_c1c2(u, 0.5, none);
  EXPECT_NEAR(c[0], quadrant_correlation(u, none, upper), 1e-12);
  EXPECT_NEAR(c[1], quadrant_correlation(u, none, lower), 1e-12);

  auto expect_near = [&](const Eigen::MatrixXd& x,
                         double tau,
                         const std::vector<double>& expected) {
    const auto actual = tools_select::get_c1c2(x, tau, none);
    EXPECT_NEAR(actual[0], expected[0], 1e-12);
    EXPECT_NEAR(actual[1], expected[1], 1e-12);
  };
  // rounding errors in the median
  Eigen::MatrixXd moved = u;
  for (Eigen::Index i = 0; i < u.size(); ++i) {
    moved(i) *= 1.0 + static_cast<double>(i % 5 - 2) * 2.3e-16;
  }
  ASSERT_GT((moved.array() != u.array()).count(), 0);
  expect_near(moved, 0.5, c);
  // exchanging the variables, and rotations by 180 and 90 degrees
  expect_near(u.rowwise().reverse(), 0.5, c);
  expect_near(1 - u.array(), 0.5, { c[1], c[0] });
  Eigen::MatrixXd rotated = u;
  rotated.col(0) = 1 - u.col(0).array();
  expect_near(rotated, -0.5, { -c[0], -c[1] });
}

TEST(bicop_select, rounding_errors_in_the_median_do_not_move_the_selection)
{
  // the second of four levels ends at the median
  FitControlsBicop controls({ BicopFamily::gaussian,
                              BicopFamily::frank,
                              BicopFamily::clayton,
                              BicopFamily::gumbel },
                            "itau");
  for (int seed = 1; seed <= 10; ++seed) {
    Bicop cop(BicopFamily::frank, 0, Eigen::VectorXd::Constant(1, 4));
    const Eigen::ArrayXXd level =
      (4 * cop.simulate(500, false, { seed }).array()).ceil();
    Eigen::MatrixXd u(500, 4);
    u << level / 4, (level - 1) / 4;
    Bicop fit;
    fit.set_var_types({ "d", "d" });
    fit.select(u, controls);
    for (double median :
         { std::nextafter(0.5, 0.0), std::nextafter(0.5, 1.0) }) {
      Bicop moved;
      moved.set_var_types({ "d", "d" });
      moved.select((u.array() == 0.5).select(median, u), controls);
      EXPECT_EQ(moved.get_family_name(), fit.get_family_name()) << seed;
      EXPECT_EQ(moved.get_rotation(), fit.get_rotation()) << seed;
    }
  }
}

TEST(bicop_select, preselection_treats_a_single_observation_as_independent)
{
  Eigen::MatrixXd u(6, 2);
  u << 0.6, 0.7, 0.7, 0.65, 0.8, 0.9, 0.9, 0.85, 0.3, 0.2, 0.2, 0.8;
  auto upper = [](double x, double y) { return (x > 0) && (y > 0); };

  auto c = tools_select::get_c1c2(u, 0.5, Eigen::VectorXd());
  EXPECT_DOUBLE_EQ(c[0], quadrant_correlation(u, Eigen::VectorXd(), upper));
  EXPECT_EQ(c[1], 0.0);
}
}

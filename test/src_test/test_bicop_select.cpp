// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "gtest/gtest.h"
#include <cmath>
#include <limits>
#include <utility>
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

TEST(bicop_select, preselection_treats_a_single_observation_as_independent)
{
  Eigen::MatrixXd u(6, 2);
  u << 0.6, 0.7, 0.7, 0.65, 0.8, 0.9, 0.9, 0.85, 0.3, 0.2, 0.2, 0.8;
  auto upper = [](double x, double y) { return (x > 0) && (y > 0); };

  auto c = tools_select::get_c1c2(u, 0.5, Eigen::VectorXd());
  EXPECT_DOUBLE_EQ(c[0], quadrant_correlation(u, Eigen::VectorXd(), upper));
  EXPECT_EQ(c[1], 0.0);
}

//! Name and rotation of each candidate, in order.
std::string
candidates(const Eigen::MatrixXd& u,
           const std::vector<BicopFamily>& families,
           bool preselect,
           bool allow_rotations = true)
{
  FitControlsBicop controls(families);
  controls.set_preselect_families(preselect);
  controls.set_allow_rotations(allow_rotations);
  std::string out;
  for (const auto& bicop : tools_select::create_candidate_bicops(u, controls)) {
    out += bicop.get_family_name() + std::to_string(bicop.get_rotation()) + " ";
  }
  return out;
}

TEST(bicop_select, candidates_follow_the_family_set_and_the_data)
{
  const auto simulate = [](BicopFamily family, int rotation, double par) {
    return Bicop(family, rotation, Eigen::VectorXd::Constant(1, par))
      .simulate(1000, false, { 1 });
  };
  const auto up = simulate(BicopFamily::clayton, 0, 4.0);
  const auto down = simulate(BicopFamily::clayton, 90, 4.0);
  const auto tll = BicopFamily::tll;

  // families without rotations, the Frank copula aside, whatever the data
  const std::vector<BicopFamily> fixed = {
    tll, BicopFamily::indep, BicopFamily::gaussian, BicopFamily::student
  };
  for (const auto& u : { up, down }) {
    for (bool preselect : { true, false }) {
      for (bool rotations : { true, false }) {
        EXPECT_EQ(candidates(u, fixed, preselect, rotations),
                  "TLL0 Independence0 Gaussian0 Student0 ");
      }
    }
  }

  // the rotations of other families follow the sign of Kendall's tau
  const std::vector<BicopFamily> rotated = { tll, BicopFamily::clayton };
  EXPECT_EQ(candidates(up, rotated, false), "TLL0 Clayton0 Clayton180 ");
  EXPECT_EQ(candidates(down, rotated, false), "TLL0 Clayton90 Clayton270 ");
  EXPECT_EQ(candidates(up, rotated, false, false), "TLL0 Clayton0 ");
  EXPECT_EQ(candidates(down, rotated, false, false), "TLL0 ");

  // preselection keeps the Frank copula only if both tails are alike
  const std::vector<BicopFamily> frank = { tll, BicopFamily::frank };
  const auto symmetric = simulate(BicopFamily::gaussian, 0, 0.5);
  EXPECT_EQ(candidates(symmetric, frank, true), "TLL0 Frank0 ");
  EXPECT_EQ(candidates(up, frank, true), "TLL0 ");
  EXPECT_EQ(candidates(down, frank, true), "TLL0 ");
  EXPECT_EQ(candidates(up, frank, false), "TLL0 Frank0 ");
}

TEST(bicop_select, negative_weights_are_rejected_for_every_family_set)
{
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(50, 2, false, { 1 });
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(50);
  for (double weight : { 1.0, -0.5 }) {
    weights(7) = weight;
    for (auto family : { BicopFamily::indep,
                         BicopFamily::gaussian,
                         BicopFamily::clayton,
                         BicopFamily::tll }) {
      const auto select = [&] {
        FitControlsBicop controls({ family });
        controls.set_weights(weights);
        Bicop().select(u, controls);
      };
      if (weight < 0.0) {
        EXPECT_THROW(select(), std::runtime_error) << get_family_name(family);
      } else {
        EXPECT_NO_THROW(select()) << get_family_name(family);
      }
    }
  }
}
}

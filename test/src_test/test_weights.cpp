// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "gtest/gtest.h"
#include <cmath>
#include <limits>
#include <vinecopulib.hpp>

namespace test_weights {
using namespace vinecopulib;

TEST(test_weights, catches_incompatible_sizes)
{
  auto u = tools_stats::simulate_uniform(20, 2, false, { 1 });
  auto w = tools_stats::simulate_uniform(9, 1, false, { 2 });
  FitControlsBicop controls;
  controls.set_weights(w);
  EXPECT_ANY_THROW(Bicop(u, controls));
  u = tools_stats::simulate_uniform(20, 4, false, { 3 });
  EXPECT_ANY_THROW(
    Vinecop(u, RVineStructure(), {}, FitControlsVinecop(controls)));
}

TEST(test_weights, a_missing_weight_discards_its_observation)
{
  // what is left has to be the fit without the observation, for every family
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Bicop cop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.5));
  const Eigen::MatrixXd u = cop.simulate(50, false, { 1 });
  Eigen::VectorXd w = Eigen::VectorXd::LinSpaced(50, 0.5, 1.5);
  w(49) = nan;
  const Eigen::MatrixXd u_left = u.topRows(49);
  FitControlsBicop controls, controls_left;
  controls.set_weights(w);
  controls_left.set_weights(w.head(49));
  EXPECT_TRUE(std::isnan(controls.get_weights()(49)));
  EXPECT_TRUE(controls.get_weights().head(49).isApprox(
    controls_left.get_weights(), 1e-14));

  for (auto family : bicop_families::all) {
    Bicop fit(family), fit_left(family);
    fit.fit(u, controls);
    fit_left.fit(u_left, controls_left);
    EXPECT_TRUE(fit.get_parameters().isApprox(fit_left.get_parameters(), 1e-5))
      << get_family_name(family);
    EXPECT_NEAR(fit.get_loglik(), fit_left.get_loglik(), 1e-8);
    EXPECT_EQ(fit.get_nobs(), static_cast<size_t>(49));
  }
  const Bicop fit(u, controls), fit_left(u_left, controls_left);
  EXPECT_EQ(fit.get_family(), fit_left.get_family());
  EXPECT_NEAR(fit.get_loglik(), fit_left.get_loglik(), 1e-8);
}

TEST(test_weights, a_missing_weight_discards_its_observation_in_a_vine)
{
  const auto pcs = std::vector<std::vector<Bicop>>{
    std::vector<Bicop>(
      3, Bicop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2))),
    std::vector<Bicop>(2),
    std::vector<Bicop>(1)
  };
  const Vinecop vine(DVineStructure({ 1, 2, 3, 4 }), pcs);
  const Eigen::MatrixXd u = vine.simulate(100, false, 1, { 1 });
  Eigen::VectorXd w = Eigen::VectorXd::LinSpaced(100, 0.5, 1.5);
  w(99) = std::numeric_limits<double>::quiet_NaN();

  auto fit = [&](const Eigen::MatrixXd& data,
                 const Eigen::VectorXd& weights,
                 bool sparse) {
    FitControlsVinecop controls(bicop_families::itau, "itau");
    controls.set_weights(weights);
    controls.set_select_trunc_lvl(sparse);
    controls.set_select_threshold(sparse);
    return Vinecop(data, RVineStructure(), {}, controls);
  };
  for (bool sparse : { false, true }) {
    const auto all = fit(u, w, sparse);
    const auto left = fit(u.topRows(99), w.head(99), sparse);
    EXPECT_EQ(all.get_trunc_lvl(), left.get_trunc_lvl());
    EXPECT_GT(all.get_trunc_lvl(), static_cast<size_t>(0));
    EXPECT_EQ(all.get_all_families(), left.get_all_families());
    EXPECT_NEAR(all.get_loglik(), left.get_loglik(), 1e-10);
  }
}

TEST(test_weights, fit_and_select_agree_without_the_discarded_observations)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const Bicop cop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2.0));
  const Eigen::MatrixXd u = cop.simulate(100, false, { 1 });
  const Eigen::VectorXd w = Eigen::VectorXd::LinSpaced(100, 0.2, 1.8);
  Eigen::MatrixXd u_missing = u;
  u_missing.col(0).tail(15).setConstant(nan);
  u_missing.col(1).segment(70, 15).setConstant(nan);
  Eigen::VectorXd w_missing = w, w_zero = w;
  w_missing.tail(30).setConstant(nan);
  w_zero.tail(30).setZero();
  const std::vector<std::pair<Eigen::MatrixXd, Eigen::VectorXd>> samples = {
    { u_missing, w }, { u, w_missing }, { u, w_zero }
  };

  for (auto family :
       { BicopFamily::clayton, BicopFamily::bb1, BicopFamily::tll }) {
    FitControlsBicop controls({ family });
    controls.set_preselect_families(false);
    controls.set_allow_rotations(false);
    controls.set_weights(w.head(70));
    Bicop left(family);
    left.fit(u.topRows(70), controls);
    for (const auto& sample : samples) {
      controls.set_weights(sample.second);
      Bicop fit(family), select;
      fit.fit(sample.first, controls);
      select.select(sample.first, controls);
      EXPECT_NEAR(fit.get_loglik(), left.get_loglik(), 1e-8)
        << get_family_name(family);
      EXPECT_NEAR(select.get_loglik(), left.get_loglik(), 1e-8)
        << get_family_name(family);
      EXPECT_TRUE(fit.get_parameters().isApprox(left.get_parameters(), 1e-5))
        << get_family_name(family);
    }
  }
}

TEST(test_weights, fit_and_select_agree_on_a_vine_with_missing_values)
{
  // a pair is weighted by the observations it has, in every way to fit it
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const Bicop cop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 1.0));
  auto pcs = Vinecop::make_pair_copula_store(4);
  for (auto& tree : pcs) {
    std::fill(tree.begin(), tree.end(), cop);
  }
  const DVineStructure structure({ 1, 2, 3, 4 });
  Eigen::MatrixXd u = Vinecop(structure, pcs).simulate(200, false, 1, { 1 });
  u.col(3).segment(50, 40).setConstant(nan);
  u.col(0).tail(30).setConstant(nan);

  for (auto family : { BicopFamily::clayton, BicopFamily::tll }) {
    FitControlsVinecop controls({ family });
    controls.set_preselect_families(false);
    controls.set_allow_rotations(false);
    controls.set_weights(Eigen::VectorXd::LinSpaced(200, 0.2, 1.8));
    Vinecop select(structure);
    select.select(u, controls);
    Vinecop fit = select, refit = select;
    fit.fit(u, controls.get_fit_controls_bicop());
    controls.set_select_families(false);
    refit.select(u, controls);
    EXPECT_NEAR(fit.get_loglik(), select.get_loglik(), 1e-8);
    EXPECT_NEAR(refit.get_loglik(), select.get_loglik(), 1e-8);
    EXPECT_NEAR(fit.get_bic(), select.get_bic(), 1e-8);
  }
}

TEST(test_weights, rejects_unusable_weights)
{
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const Eigen::VectorXd ones = Eigen::VectorXd::Ones(20);
  Eigen::VectorXd infinite = ones, negative = ones;
  infinite(3) = inf;
  negative(3) = -1.0;
  FitControlsBicop controls;
  FitControlsVinecop controls_vine;
  for (const Eigen::VectorXd& w : { infinite,
                                    negative,
                                    Eigen::VectorXd(0 * ones),
                                    Eigen::VectorXd(nan * ones),
                                    Eigen::VectorXd(1e308 * ones) }) {
    EXPECT_THROW(controls.set_weights(w), std::runtime_error);
    EXPECT_THROW(controls_vine.set_weights(w), std::runtime_error);
  }
  EXPECT_NO_THROW(controls.set_weights(Eigen::VectorXd()));
  EXPECT_EQ(controls.get_weights().size(), 0);
}

TEST(test_weights, fits_need_a_complete_observation)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(20, 2, false, { 1 });
  Eigen::MatrixXd incomplete = u;
  incomplete.col(0).head(10).setConstant(nan);
  incomplete.col(1).tail(10).setConstant(nan);
  // the only observations with a positive weight are incomplete
  Eigen::MatrixXd half = u;
  half.col(0).head(10).setConstant(nan);
  Eigen::VectorXd w = Eigen::VectorXd::Zero(20);
  w.head(10).setOnes();
  FitControlsBicop weighted;
  weighted.set_weights(w);

  for (auto family : bicop_families::all) {
    Bicop cop(family);
    if (family == BicopFamily::indep) {
      EXPECT_NO_THROW(cop.fit(incomplete));
      continue;
    }
    EXPECT_THROW(cop.fit(incomplete), std::runtime_error)
      << get_family_name(family);
    EXPECT_THROW(cop.fit(half, weighted), std::runtime_error)
      << get_family_name(family);
  }
  // as with any sample too small to select from
  EXPECT_EQ(Bicop(incomplete).get_family(), BicopFamily::indep);

  Bicop cop(BicopFamily::gaussian);
  cop.fit(u);
  EXPECT_EQ(cop.loglik(incomplete), 0.0);
  EXPECT_THROW(cop.bic(incomplete), std::runtime_error);
  EXPECT_THROW(cop.mbic(incomplete), std::runtime_error);
}

TEST(test_weights, enter_the_loglik_of_every_family)
{
  Bicop cop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 3.0));
  const Eigen::MatrixXd u = cop.simulate(100, false, { 1 });
  // both variables in five levels, with the left limits in the last columns
  Eigen::MatrixXd u_disc(100, 4);
  u_disc.leftCols(2) = (u.array() * 5.0).ceil() / 5.0;
  u_disc.rightCols(2) = u_disc.leftCols(2).array() - 0.2;
  FitControlsBicop controls;
  controls.set_weights(Eigen::VectorXd::LinSpaced(100, 0.1, 3.0));
  const Eigen::VectorXd w = controls.get_weights();

  for (auto family : bicop_families::all) {
    for (const std::string type : { "c", "d" }) {
      Bicop fit(family);
      fit.set_var_types({ type, type });
      const Eigen::MatrixXd& data = (type == "c") ? u : u_disc;
      fit.fit(data, controls);
      const Eigen::VectorXd log_pdf = fit.pdf(data).array().log();
      EXPECT_NEAR(fit.get_loglik(), w.dot(log_pdf), 1e-8)
        << get_family_name(family) << " " << type;
    }
  }
}

TEST(test_weights, works_in_bicop_select)
{
  // if half of the weights are zero
  auto u = tools_stats::simulate_uniform(200, 2, false, { 1 });
  Eigen::VectorXd w = Eigen::VectorXd::Zero(200);
  w.head(100) = Eigen::VectorXd::Ones(100);

  FitControlsBicop controls(bicop_families::parametric);
  auto cop_uw = Bicop(u.block(0, 0, 100, 2), controls);
  controls.set_weights(w);
  auto cop_w = Bicop(u, controls);
  EXPECT_EQ(cop_uw.get_family(), cop_w.get_family());
  EXPECT_EQ(cop_uw.get_parameters(), cop_w.get_parameters());
}

TEST(test_weights, works_in_vinecop_select)
{
  // if half of the weights are zero
  auto u = tools_stats::simulate_uniform(200, 7, false, { 1 });
  Eigen::VectorXd w = Eigen::VectorXd::Zero(200);
  w.head(100) = Eigen::VectorXd::Ones(100);

  FitControlsBicop controls(bicop_families::parametric);
  auto cop_uw = Vinecop(
    u.block(0, 0, 100, 7), RVineStructure(), {}, FitControlsVinecop(controls));
  controls.set_weights(w);
  auto cop_w = Vinecop(u, RVineStructure(), {}, FitControlsVinecop(controls));
  EXPECT_EQ(cop_uw.get_all_families(), cop_w.get_all_families());
  EXPECT_EQ(cop_uw.get_all_parameters(), cop_w.get_all_parameters());
}
}

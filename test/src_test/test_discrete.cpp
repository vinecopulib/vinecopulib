// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "gtest/gtest.h"
#include <boost/math/distributions/negative_binomial.hpp>
#include <cmath>
#include <cstring>
#include <limits>
#include <vinecopulib.hpp>
#include <vinecopulib/vinecop/tools_select.hpp>
#include <wdm/eigen.hpp>

namespace test_discrete {

using namespace vinecopulib;

TEST(discrete, bicop)
{
  for (auto rot : { 0, 90, 180, 270 }) {
    auto bc = Bicop(BicopFamily::clayton, rot, Eigen::VectorXd::Constant(1, 3));
    auto u = bc.simulate(1000, true, { 1 });

    Eigen::MatrixXd u_disc(u.rows(), 4);
    u_disc.col(0) = (u.col(0).array() * 5).ceil() / 5;
    u_disc.col(2) = (u.col(0).array() * 5).floor() / 5;
    u_disc.col(1) = (u.col(1).array() * 5).ceil() / 5;
    u_disc.col(3) = (u.col(1).array() * 5).floor() / 5;

    // c_c
    EXPECT_GE(bc.pdf(u.topRows(20)).minCoeff(), 0);
    bc.fit(u);
    EXPECT_NEAR(bc.get_parameters()(0), 3, 0.5);

    // d_c
    Eigen::MatrixXd uu(u.rows(), 3);
    uu.col(0) = u_disc.col(0);
    uu.col(1) = u.col(1);
    uu.col(2) = u_disc.col(2);
    bc.set_var_types({ "d", "c" });
    EXPECT_GE(bc.pdf(uu.topRows(20)).minCoeff(), 0);
    bc.fit(uu);
    EXPECT_NEAR(bc.get_parameters()(0), 3, 0.5);
    EXPECT_EQ(bc.cdf(uu.topRows(20)),
              bc.with_var_types().cdf(uu.leftCols(2).topRows(20)));

    // c_d
    uu = Eigen::MatrixXd(u.rows(), 4);
    uu.col(0) = u.col(0);
    uu.col(2) = u.col(0);
    uu.col(1) = u_disc.col(1);
    uu.col(3) = u_disc.col(3);
    bc.set_var_types({ "c", "d" });
    EXPECT_GE(bc.pdf(uu.topRows(20)).minCoeff(), 0);
    bc.fit(uu);
    EXPECT_NEAR(bc.get_parameters()(0), 3, 0.5);
    EXPECT_EQ(bc.cdf(uu.topRows(20)),
              bc.with_var_types().cdf(uu.leftCols(2).topRows(20)));

    // d_d
    uu = u_disc;
    bc.set_var_types({ "d", "d" });
    EXPECT_GE(bc.pdf(uu.topRows(20)).minCoeff(), 0);
    bc.fit(uu);
    EXPECT_NEAR(bc.get_parameters()(0), 3, 0.5);
    EXPECT_EQ(bc.cdf(uu.topRows(20)),
              bc.with_var_types().cdf(uu.leftCols(2).topRows(20)));
    bc.select(uu.topRows(20)); // all families

    // tll
    bc.select(uu.topRows(20), FitControlsBicop({ BicopFamily::tll }));
    bc.parameters_to_tau(bc.get_parameters());
  }
}

TEST(zero_inflated, bicop)
{

  for (auto rot : { 0, 90, 180, 270 }) {
    auto bc = Bicop(BicopFamily::clayton, rot, Eigen::VectorXd::Constant(1, 3));
    auto tau = bc.parameters_to_tau(Eigen::VectorXd::Constant(1, 3));
    auto u = bc.simulate(1000, true, { 1 });

    auto thresh = Eigen::VectorXd::Constant(u.rows(), 0.1);
    auto zero = Eigen::VectorXd::Zero(u.rows());

    Eigen::MatrixXd u_disc(u.rows(), 4);
    u_disc.col(0) = u.col(0).cwiseMax(thresh);
    u_disc.col(2) = (u.col(0).array() < 0.1).select(zero, u.col(0));
    u_disc.col(1) = u.col(1).cwiseMax(thresh);
    u_disc.col(3) = (u.col(1).array() < 0.1).select(zero, u.col(1));

    // c_c
    EXPECT_GE(bc.pdf(u.topRows(20)).minCoeff(), 0);
    bc.fit(u);
    EXPECT_NEAR(bc.get_parameters()(0), 3, 0.5);

    // d_c
    Eigen::MatrixXd uu(u.rows(), 3);
    uu.col(0) = u_disc.col(0);
    uu.col(1) = u.col(1);
    uu.col(2) = u_disc.col(2);
    bc = Bicop(BicopFamily::clayton, rot, Eigen::VectorXd::Constant(1, 3));
    bc.set_var_types({ "d", "c" });
    EXPECT_GE(bc.pdf(uu.topRows(20)).minCoeff(), 0);
    bc.fit(uu);
    EXPECT_NEAR(bc.get_parameters()(0), 3, 0.5);
    EXPECT_EQ(bc.cdf(uu.topRows(20)),
              bc.with_var_types().cdf(uu.leftCols(2).topRows(20)));
    // tll
    // The whole sample, not topRows(20): now that the latent sample
    // reaches the fit, 20 observations no longer identify the density.
    bc.select(uu, FitControlsBicop({ BicopFamily::tll }));
    EXPECT_NEAR(bc.parameters_to_tau(bc.get_parameters()), tau, 0.15);

    // c_d
    uu = Eigen::MatrixXd(u.rows(), 4);
    uu.col(0) = u.col(0);
    uu.col(2) = u.col(0);
    uu.col(1) = u_disc.col(1);
    uu.col(3) = u_disc.col(3);
    bc = Bicop(BicopFamily::clayton, rot, Eigen::VectorXd::Constant(1, 3));
    bc.set_var_types({ "c", "d" });
    EXPECT_GE(bc.pdf(uu.topRows(20)).minCoeff(), 0);
    bc.fit(uu);
    EXPECT_NEAR(bc.get_parameters()(0), 3, 0.5);
    EXPECT_EQ(bc.cdf(uu.topRows(20)),
              bc.with_var_types().cdf(uu.leftCols(2).topRows(20)));
    // tll
    // The whole sample, not topRows(20): now that the latent sample
    // reaches the fit, 20 observations no longer identify the density.
    bc.select(uu, FitControlsBicop({ BicopFamily::tll }));
    EXPECT_NEAR(bc.parameters_to_tau(bc.get_parameters()), tau, 0.15);

    // d_d
    uu = u_disc;
    bc = Bicop(BicopFamily::clayton, rot, Eigen::VectorXd::Constant(1, 3));
    bc.set_var_types({ "d", "d" });
    EXPECT_GE(bc.pdf(uu.topRows(20)).minCoeff(), 0);
    bc.fit(uu);
    EXPECT_NEAR(bc.get_parameters()(0), 3, 0.5);
    EXPECT_EQ(bc.cdf(uu.topRows(20)),
              bc.with_var_types().cdf(uu.leftCols(2).topRows(20)));
    bc.select(uu.topRows(20)); // all families

    // tll
    // The whole sample, not topRows(20): now that the latent sample
    // reaches the fit, 20 observations no longer identify the density.
    bc.select(uu, FitControlsBicop({ BicopFamily::tll }));
    EXPECT_NEAR(bc.parameters_to_tau(bc.get_parameters()), tau, 0.15);
  }
}

TEST(discrete, vinecop)
{
  auto pair_copulas = Vinecop::make_pair_copula_store(5);
  for (size_t t = 0; t < 4; t++) {
    for (auto& pc : pair_copulas[t]) {
      auto par =
        Eigen::VectorXd::Constant(1, 2.0 / (static_cast<double>(t) + 1.0));
      pc = Bicop(BicopFamily::clayton, 90, par);
    }
  }
  RVineStructure str(std::vector<size_t>{ 1, 2, 3, 4, 5 });
  auto var_types = std::vector<std::string>{ "d", "c", "d", "d", "c" };
  Vinecop vc(str, pair_copulas, var_types);

  // simulate data with continuous and discrete variables
  size_t n = 500;
  auto utmp = vc.simulate(n, true, 1, { 1 });
  Eigen::MatrixXd u(n, 5 + 3); // 3 discrete vars
  u.leftCols(5) = utmp;

  u.col(0) = (utmp.col(0).array() * 10).ceil() / 10;
  u.col(5 + 0) = (utmp.col(0).array() * 10).floor() / 10;

  u.col(2) = (utmp.col(2).array() * 10).ceil() / 10;
  u.col(5 + 1) = (utmp.col(2).array() * 10).floor() / 10;

  u.col(3) = (utmp.col(3).array() * 10).ceil() / 10;
  u.col(5 + 2) = (utmp.col(3).array() * 10).floor() / 10;
  auto u_compact = u;

  // fit vine
  auto controls = FitControlsVinecop({ BicopFamily::clayton });
  auto vc2 = vc;
  // controls.set_show_trace(true);
  vc2.select(u, controls);
  vc2.pdf(u);

  // check output
  auto pcs = vc2.get_all_pair_copulas();
  for (size_t t = 0; t < 4; t++) {
    for (const auto& pc : pcs[t]) {
      EXPECT_EQ(pc.get_rotation(), 90);
      EXPECT_NEAR(
        pc.get_parameters()(0), 2.0 / (static_cast<double>(t) + 1.0), 0.5);
    }
  }

  for (auto& pc : pcs[0])
    pc.set_parameters(Eigen::VectorXd::Constant(1, 1));
  Vinecop vc3(vc2.get_rvine_structure(), pcs, var_types);
  vc3.fit(u, controls);

  ASSERT_TRUE(vc2.str() == vc3.str());

  // test other input format
  u = Eigen::MatrixXd(n, 10);
  u.leftCols(5) = utmp;
  u.rightCols(5) = utmp;
  u.col(0) = (utmp.col(0).array() * 10).ceil() / 10;
  u.col(5) = (utmp.col(0).array() * 10).floor() / 10;
  u.col(2) = (utmp.col(2).array() * 10).ceil() / 10;
  u.col(7) = (utmp.col(2).array() * 10).floor() / 10;
  u.col(3) = (utmp.col(3).array() * 10).ceil() / 10;
  u.col(8) = (utmp.col(3).array() * 10).floor() / 10;
  EXPECT_TRUE(
    vc.pdf(u_compact.topRows(100)).isApprox(vc.pdf(u.topRows(100)), 1e-12));
  EXPECT_TRUE(
    vc.rosenblatt(u_compact.topRows(100), 1, true, { 5 })
      .isApprox(vc.rosenblatt(u.topRows(100), 1, true, { 5 }), 1e-12));
  vc2.select(u, controls);
  vc2.pdf(u);
  pcs = vc2.get_all_pair_copulas();
  for (size_t t = 0; t < 4; t++) {
    for (const auto& pc : pcs[t]) {
      EXPECT_EQ(pc.get_rotation(), 90);
      EXPECT_NEAR(
        pc.get_parameters()(0), 2.0 / (static_cast<double>(t) + 1.0), 0.5);
    }
  }

  // test for approximate uniformity of rosenblatt transformation
  auto u4 = vc.rosenblatt(u.topRows(100), 1, true, { 5 });
  for (int i = 0; i < 5; i++) {
    auto w = tools_stats::to_pseudo_obs(u4.col(i));
    // close to KS test with FWER ~ 0.001
    EXPECT_LE(std::sqrt(n) * (u4.col(i) - w).cwiseAbs().maxCoeff(), 3.5);
    // Kendall's tau test with FWER ~ 0.0001
    for (int j = i + 1; j < 5; j++) {
      EXPECT_GE(wdm::Indep_test(wdm::utils::convert_vec(u4.col(i)),
                                wdm::utils::convert_vec(u4.col(j)),
                                "kendall")
                  .p_value(),
                0.0001);
    }
  }

  // only check that it works
  vc.inverse_rosenblatt(u.topRows(10));
}

TEST(zero_inflated, vinecop)
{
  auto pair_copulas = Vinecop::make_pair_copula_store(5);
  for (size_t t = 0; t < 4; t++) {
    for (auto& pc : pair_copulas[t]) {
      auto par =
        Eigen::VectorXd::Constant(1, 2.0 / (static_cast<double>(t) + 1.0));
      pc = Bicop(BicopFamily::clayton, 90, par);
    }
  }
  RVineStructure str(std::vector<size_t>{ 1, 2, 3, 4, 5 });
  Vinecop vc(str, pair_copulas, { "d", "c", "d", "d", "c" });

  // simulate data with continuous and zero-inflated variables
  auto utmp = vc.simulate(500, true, 1, { 1 });
  Eigen::MatrixXd u(utmp.rows(), 5 + 3); // 3 discrete vars
  u.leftCols(5) = utmp;

  auto thresh = Eigen::VectorXd::Constant(utmp.rows(), 0.1);
  auto zero = Eigen::VectorXd::Zero(utmp.rows());
  u.col(0) = utmp.col(0).cwiseMax(thresh);
  u.col(5 + 0) = (utmp.col(0).array() < 0.1).select(zero, u.col(0));

  u.col(2) = utmp.col(2).cwiseMax(thresh);
  u.col(5 + 1) = (utmp.col(2).array() < 0.1).select(zero, u.col(2));

  u.col(3) = utmp.col(3).cwiseMax(thresh);
  u.col(5 + 2) = (utmp.col(3).array() < 0.1).select(zero, u.col(3));

  // fit vine
  auto controls = FitControlsVinecop({ BicopFamily::clayton });
  // controls.set_show_trace(true);
  vc.select(u, controls);
  vc.pdf(u);

  // check output
  auto pcs = vc.get_all_pair_copulas();
  for (size_t t = 0; t < 4; t++) {
    for (const auto& pc : pcs[t]) {
      EXPECT_EQ(pc.get_rotation(), 90);
      EXPECT_NEAR(
        pc.get_parameters()(0), 2.0 / (static_cast<double>(t) + 1.0), 0.5);
    }
  }
}

TEST(discrete, check_d_d_stability)
{
  constexpr size_t n = 200;
  constexpr double rho_true = 0.6;

  auto cop =
    Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, rho_true));
  auto u = cop.simulate(n, false, { 5 });

  auto nbinom1 =
    boost::math::negative_binomial_distribution<>(2, 2.0 / (302.0));
  auto nbinom2 = boost::math::negative_binomial_distribution<>(2, 1.0 / (51.0));

  Eigen::MatrixXd u_disc(n, 4);
  for (size_t i = 0; i < n; ++i) {
    const double x1 = boost::math::quantile(nbinom1, u(i, 0));
    const double x2 = boost::math::quantile(nbinom2, u(i, 1));

    u_disc(i, 0) = boost::math::cdf(nbinom1, x1);
    u_disc(i, 1) = boost::math::cdf(nbinom2, x2);
    u_disc(i, 2) = boost::math::cdf(nbinom1, std::max(x1 - 1, 0.0));
    u_disc(i, 3) = boost::math::cdf(nbinom2, std::max(x2 - 1, 0.0));
  }

  const std::vector<std::string> var_types = { "d", "d" };
  auto vine_controls = FitControlsVinecop({ BicopFamily::gaussian }, "mle");
  auto bicop_controls = FitControlsBicop({ BicopFamily::gaussian }, "mle");

  auto vinecop_fit =
    Vinecop(u_disc, RVineStructure(), var_types, vine_controls);
  auto vinecop_fit2 = Vinecop(
    u_disc, vinecop_fit.get_rvine_structure(), var_types, vine_controls);

  Bicop bicop_fit;
  bicop_fit.set_var_types(var_types);
  bicop_fit.select(u_disc, bicop_controls);

  const double vine1 =
    vinecop_fit.get_all_pair_copulas().at(0).at(0).get_parameters()(0);
  const double vine2 =
    vinecop_fit2.get_all_pair_copulas().at(0).at(0).get_parameters()(0);
  const double bicop = bicop_fit.get_parameters()(0);

  EXPECT_NEAR(vine1, vine2, 1e-2);
  EXPECT_NEAR(vine1, bicop, 1e-2);
  EXPECT_NEAR(vine2, bicop, 1e-2);
}

// When an atom is narrower than the 5e-5 cutoff, pdf_d_d replaces the
// difference quotient in that argument by an h-function evaluated at the atom's
// midpoint. Both h-function evaluations have to use the same midpoint, so the
// result is the difference quotient of the remaining argument.
TEST(discrete, d_d_degenerate_branch_uses_the_atom_midpoint)
{
  const auto par = Eigen::VectorXd::Constant(1, 0.6);
  const auto reference = Bicop(BicopFamily::gaussian, 0, par);
  auto bicop = Bicop(BicopFamily::gaussian, 0, par);
  bicop.set_var_types({ "d", "d" });

  const double narrow = 4e-5; // below the cutoff; the wide atom is 0.4
  Eigen::MatrixXd u(1, 4);
  Eigen::MatrixXd upper(1, 2), lower(1, 2);

  // narrow atom in the first argument: h1 collapsed in u1, differenced in u2
  u << 0.5, 0.7, 0.5 - narrow, 0.3;
  const double mid1 = (u(0, 0) + u(0, 2)) / 2;
  upper << mid1, u(0, 1);
  lower << mid1, u(0, 3);
  EXPECT_NEAR(bicop.pdf(u)(0),
              (reference.hfunc1(upper)(0) - reference.hfunc1(lower)(0)) /
                (u(0, 1) - u(0, 3)),
              1e-12);

  // and the mirror case: h2 collapsed in u2, differenced in u1
  u << 0.7, 0.5, 0.3, 0.5 - narrow;
  const double mid2 = (u(0, 1) + u(0, 3)) / 2;
  upper << u(0, 0), mid2;
  lower << u(0, 2), mid2;
  EXPECT_NEAR(bicop.pdf(u)(0),
              (reference.hfunc2(upper)(0) - reference.hfunc2(lower)(0)) /
                (u(0, 0) - u(0, 2)),
              1e-12);
}

// Regression test for PR #700: the per-row parameter evaluation in the
// discrete leaves (pdf_c_d, pdf_d_d and the discrete branches of hfunc1 /
// hfunc2) must not index the parameter matrix row-by-row for families whose
// parameter matrix is neither 1 x p nor n x p. Two such shapes exist:
//   - a parameterless family (independence, 0 x 0 parameters); and
//   - a nonparametric family (tll, a 30 x 30 interpolation grid).
// Both used to read out of bounds (Eigen abort with assertions on, silent UB
// under -DNDEBUG) whenever a discrete variable was involved.
TEST(discrete, edge_case_parameter_shapes)
{
  // Discretized sample from a Clayton copula.
  auto clayton =
    Bicop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 3));
  auto u = clayton.simulate(200, true, { 1 });

  Eigen::MatrixXd u_disc(u.rows(), 4);
  u_disc.col(0) = (u.col(0).array() * 5).ceil() / 5;
  u_disc.col(2) = (u.col(0).array() * 5).floor() / 5;
  u_disc.col(1) = (u.col(1).array() * 5).ceil() / 5;
  u_disc.col(3) = (u.col(1).array() * 5).floor() / 5;

  // d_c / c_d layouts reuse the discrete corner columns.
  Eigen::MatrixXd u_dc(u.rows(), 3);
  u_dc.col(0) = u_disc.col(0);
  u_dc.col(1) = u.col(1);
  u_dc.col(2) = u_disc.col(2);

  Eigen::MatrixXd u_cd(u.rows(), 4);
  u_cd.col(0) = u.col(0);
  u_cd.col(2) = u.col(0);
  u_cd.col(1) = u_disc.col(1);
  u_cd.col(3) = u_disc.col(3);

  // Parameterless family: independence has a 0 x 0 parameter matrix. Its
  // density is 1 everywhere, discrete margins included, in every layout.
  auto check_indep = [](const std::vector<std::string>& var_types,
                        const Eigen::MatrixXd& uu) {
    auto indep = Bicop(BicopFamily::indep);
    indep.set_var_types(var_types);
    Eigen::VectorXd pdf;
    ASSERT_NO_THROW(pdf = indep.pdf(uu));
    EXPECT_LE((pdf.array() - 1.0).abs().maxCoeff(), 1e-10);
    EXPECT_NO_THROW(indep.hfunc1(uu));
    EXPECT_NO_THROW(indep.hfunc2(uu));
  };
  check_indep({ "d", "d" }, u_disc);
  check_indep({ "c", "d" }, u_cd);
  check_indep({ "d", "c" }, u_dc);

  // Nonparametric family: tll stores a 30 x 30 grid. Evaluating on more than
  // 30 rows must not index the grid row-by-row.
  ASSERT_GT(u_disc.rows(), 30);
  auto tll = Bicop();
  tll.set_var_types({ "d", "d" });
  tll.select(u_disc, FitControlsBicop({ BicopFamily::tll }));
  Eigen::VectorXd pdf_tll;
  ASSERT_NO_THROW(pdf_tll = tll.pdf(u_disc));
  EXPECT_GE(pdf_tll.minCoeff(), 0);
  EXPECT_TRUE(pdf_tll.allFinite());
  EXPECT_NO_THROW(tll.hfunc1(u_disc));
  EXPECT_NO_THROW(tll.hfunc2(u_disc));
}

// A discrete/continuous density must satisfy, for every u2,
//
//     sum_atoms c(u1, u2) * (u1 - u1^-)  =  h2(1, u2) - h2(0, u2)  =  1,
//
// because the difference quotients telescope over the atoms. KernelBicop used
// to override pdf / hfunc1 / hfunc2 and return the *continuous* density at the
// atom midpoint instead, which violates this by up to 10% and does not converge
// away as the atoms shrink. The parametric families satisfy it exactly, so the
// same check is run on gaussian as a control.
TEST(discrete, kernel_pdf_is_normalized)
{
  auto gauss =
    Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.6));
  auto u = gauss.simulate(2000, true, { 7 });

  // Fit continuously and declare the types afterwards, so this exercises the
  // evaluation path alone and not the (separate) discrete fit.
  auto tll = Bicop();
  tll.select(u, FitControlsBicop({ BicopFamily::tll }));

  for (const auto& family : { BicopFamily::tll, BicopFamily::gaussian }) {
    auto bc = family == BicopFamily::tll ? tll : gauss;
    bc.set_var_types({ "d", "c" });
    for (size_t k : { 2, 8, 32 }) {
      for (double u2 : { 0.1, 0.5, 0.9 }) {
        Eigen::MatrixXd uu(k, 4);
        for (size_t i = 0; i < k; ++i) {
          uu(i, 0) = static_cast<double>(i + 1) / static_cast<double>(k);
          uu(i, 2) = static_cast<double>(i) / static_cast<double>(k);
          uu(i, 1) = u2;
          uu(i, 3) = u2;
        }
        const auto pdf = bc.pdf(uu);
        const double mass =
          (pdf.array() * (uu.col(0) - uu.col(2)).array()).sum();
        EXPECT_NEAR(mass, 1.0, 1e-6) << "family " << bc.get_family_name()
                                     << ", k = " << k << ", u2 = " << u2;
      }
    }
  }
}

// TllBicop::fit computes a latent sample for discrete data via
// find_latent_sample. Its result used to be assigned to `psobs` and never fed
// back into `z_data`, so the fitted grid was bit-identical to the one the same
// data produces when declared continuous -- i.e. declaring a variable discrete
// had no effect on the fit at all.
TEST(discrete, kernel_fit_uses_the_latent_sample)
{
  auto gauss =
    Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.6));
  auto u = gauss.simulate(2000, true, { 3 });

  Eigen::MatrixXd u_disc(u.rows(), 4);
  u_disc.col(0) = (u.col(0).array() * 5).ceil() / 5;
  u_disc.col(2) = (u.col(0).array() * 5).floor() / 5;
  u_disc.col(1) = (u.col(1).array() * 5).ceil() / 5;
  u_disc.col(3) = (u.col(1).array() * 5).floor() / 5;

  auto cont = Bicop();
  cont.select(u_disc.leftCols(2), FitControlsBicop({ BicopFamily::tll }));

  auto disc = Bicop();
  disc.set_var_types({ "d", "d" });
  disc.select(u_disc, FitControlsBicop({ BicopFamily::tll }));

  const double diff =
    (disc.get_parameters() - cont.get_parameters()).array().abs().maxCoeff();
  EXPECT_GT(diff, 1e-6);
}

TEST(discrete, kernel_fit_ignores_rounding_noise_within_an_atom)
{
  // rows of one atom a few ulps apart must fit as exact ties
  auto gauss =
    Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.6));
  auto u = gauss.simulate(3000, true, { 3 });

  Eigen::MatrixXd exact(u.rows(), 4);
  exact.col(0) = (u.col(0).array() * 31).ceil() / 31;
  exact.col(2) = (u.col(0).array() * 31).floor() / 31;
  exact.col(1) = u.col(1);
  exact.col(3) = u.col(1);

  Eigen::MatrixXd noisy = exact;
  const double eps = std::numeric_limits<double>::epsilon();
  for (Eigen::Index i = 0; i < noisy.rows(); ++i) {
    const double step = static_cast<double>(static_cast<int>(i % 9) - 4) * eps;
    noisy(i, 0) = std::min(exact(i, 0) * (1.0 + step), 1.0);
    noisy(i, 2) = exact(i, 2) * (1.0 - step);
  }

  auto controls = FitControlsBicop({ BicopFamily::tll });
  auto fit_exact = Bicop();
  fit_exact.set_var_types({ "d", "c" });
  fit_exact.select(exact, controls);
  auto fit_noisy = Bicop();
  fit_noisy.set_var_types({ "d", "c" });
  fit_noisy.select(noisy, controls);

  const double diff = (fit_noisy.get_parameters() - fit_exact.get_parameters())
                        .array()
                        .abs()
                        .maxCoeff();
  EXPECT_LT(diff, 1e-10);
  EXPECT_NEAR(fit_noisy.get_npars(), fit_exact.get_npars(), 1e-9);
}

TEST(discrete, kernel_fit_ignores_rounding_noise_in_tied_continuous_data)
{
  // a continuous argument's ties split by a few ulps must fit as exact ties,
  // in the latent draw as well as in the ranks
  auto gauss =
    Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.6));
  auto u = gauss.simulate(3000, true, { 3 });

  Eigen::MatrixXd exact(u.rows(), 4);
  exact.col(0) = (u.col(0).array() * 31).ceil() / 31;
  exact.col(2) = (u.col(0).array() * 31).floor() / 31;
  exact.col(1) = ((u.col(1).array() * 200).floor() + 0.5) / 200;
  exact.col(3) = exact.col(1);

  Eigen::MatrixXd noisy = exact;
  const double eps = std::numeric_limits<double>::epsilon();
  for (Eigen::Index i = 0; i < noisy.rows(); ++i) {
    const double step = static_cast<double>(static_cast<int>(i % 9) - 4) * eps;
    noisy(i, 1) = exact(i, 1) * (1.0 + step);
    noisy(i, 3) = noisy(i, 1);
  }

  auto controls = FitControlsBicop({ BicopFamily::tll });
  auto fit_exact = Bicop();
  fit_exact.set_var_types({ "d", "c" });
  fit_exact.select(exact, controls);
  auto fit_noisy = Bicop();
  fit_noisy.set_var_types({ "d", "c" });
  fit_noisy.select(noisy, controls);

  const double diff = (fit_noisy.get_parameters() - fit_exact.get_parameters())
                        .array()
                        .abs()
                        .maxCoeff();
  EXPECT_LT(diff, 1e-10);
}

// a flipped discrete pair evaluates as the original, bit for bit
TEST(discrete, a_flipped_kernel_pair_evaluates_as_the_original)
{
  for (double rho : { 0.6, 0.97 }) {
    auto gauss =
      Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, rho));
    auto u = gauss.simulate(2000, true, { 7 });
    for (const auto& types :
         std::vector<std::vector<std::string>>{ { "d", "c" }, { "d", "d" } }) {
      Eigen::MatrixXd data(u.rows(), 4);
      data.col(0) = (u.col(0).array() * 12).ceil() / 12;
      data.col(2) = (u.col(0).array() * 12).floor() / 12;
      if (types[1] == "d") {
        data.col(1) = (u.col(1).array() * 9).ceil() / 9;
        data.col(3) = (u.col(1).array() * 9).floor() / 9;
      } else {
        data.col(1) = u.col(1);
        data.col(3) = u.col(1);
      }
      auto pair = Bicop();
      pair.set_var_types(types);
      pair.select(data, FitControlsBicop({ BicopFamily::tll }));
      auto flipped = pair;
      flipped.flip();

      Eigen::MatrixXd swapped(data.rows(), 4);
      swapped << data.col(1), data.col(0), data.col(3), data.col(2);
      auto same = [](const Eigen::VectorXd& a, const Eigen::VectorXd& b) {
        return (a.array() == b.array()).all();
      };
      EXPECT_TRUE(same(pair.pdf(data), flipped.pdf(swapped)))
        << "rho = " << rho;
      EXPECT_TRUE(same(pair.cdf(data), flipped.cdf(swapped)))
        << "rho = " << rho;
      EXPECT_TRUE(same(pair.hfunc1(data), flipped.hfunc2(swapped)))
        << "rho = " << rho;
      EXPECT_TRUE(same(pair.hfunc2(data), flipped.hfunc1(swapped)))
        << "rho = " << rho;
    }
  }
}

// a pair fitted swapped and flipped back is the same fit, bit for bit
TEST(discrete, kernel_fit_does_not_depend_on_argument_order)
{
  auto controls = FitControlsBicop({ BicopFamily::tll });
  for (int seed = 0; seed < 10; ++seed) {
    const Eigen::MatrixXd u =
      tools_stats::simulate_uniform(1000, 2, false, { seed });
    const Eigen::MatrixXd upper = (u.array() * 12).ceil() / 12;
    const Eigen::MatrixXd lower = (u.array() * 12).floor() / 12;
    const std::vector<std::pair<std::vector<std::string>, Eigen::MatrixXd>>
      cases = {
        { { "c", "c" }, u },
        { { "d", "c" },
          (Eigen::MatrixXd(u.rows(), 4) << upper.col(0),
           u.col(1),
           lower.col(0),
           u.col(1))
            .finished() },
        { { "d", "d" },
          (Eigen::MatrixXd(u.rows(), 4) << upper, lower).finished() },
      };
    for (const auto& [types, data] : cases) {
      Eigen::MatrixXd swapped = data;
      swapped.col(0).swap(swapped.col(1));
      if (data.cols() == 4) {
        swapped.col(2).swap(swapped.col(3));
      }
      auto pair = Bicop();
      pair.set_var_types(types);
      pair.select(data, controls);
      auto reversed = Bicop();
      reversed.set_var_types({ types[1], types[0] });
      reversed.select(swapped, controls);
      reversed.flip();
      const std::string label =
        types[0] + types[1] + ", seed " + std::to_string(seed);
      EXPECT_TRUE(pair.get_parameters() == reversed.get_parameters()) << label;
      EXPECT_EQ(pair.get_loglik(), reversed.get_loglik()) << label;
      EXPECT_EQ(pair.get_npars(), reversed.get_npars()) << label;
    }
  }
}

// a discrete fit moves by about as little as its data: here a crowd of values
// a hair's breadth apart, under noise keyed on each value, as rounding is
TEST(discrete, kernel_fit_moves_continuously_with_its_data)
{
  auto gauss =
    Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.7));
  auto u = gauss.simulate(2000, true, { 11 });
  Eigen::MatrixXd data(u.rows(), 4);
  data.col(0) = (u.col(0).array() * 12).ceil() / 12;
  data.col(2) = (u.col(0).array() * 12).floor() / 12;
  for (Eigen::Index i = 0; i < u.rows(); ++i) {
    // a quarter of the rows crowd below 1, 0.5e-11 to 1.5e-11 apart
    data(i, 1) = (i % 4 == 0) ? 1.0 - 0.9e-6 -
                                  static_cast<double>(i) * 1e-11 *
                                    (1.0 + 0.5 * std::sin(i))
                              : u(i, 1);
    data(i, 3) = data(i, 1);
  }
  auto controls = FitControlsBicop({ BicopFamily::tll });
  auto fit = [&](const Eigen::MatrixXd& x) {
    auto pair = Bicop();
    pair.set_var_types({ "d", "c" });
    pair.select(x, controls);
    return Eigen::MatrixXd(pair.get_parameters());
  };
  const Eigen::MatrixXd base = fit(data);
  for (uint64_t rep = 1; rep <= 3; ++rep) {
    Eigen::MatrixXd noisy = data;
    for (Eigen::Index i = 0; i < noisy.rows(); ++i) {
      for (Eigen::Index j : { 0, 1, 2 }) {
        // a pseudo-random relative error of up to 1e-13, keyed on the value
        uint64_t bits;
        std::memcpy(&bits, &data(i, j), sizeof bits);
        uint64_t key = (bits ^ rep) + 0x9e3779b97f4a7c15ULL;
        key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
        key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
        key ^= key >> 31;
        const double xi =
          static_cast<double>(key >> 11) / 9007199254740992.0 * 2.0 - 1.0;
        noisy(i, j) = std::min(data(i, j) * (1.0 + 1e-13 * xi), 1.0);
      }
      noisy(i, 3) = noisy(i, 1);
    }
    EXPECT_LT((fit(noisy) - base).array().abs().maxCoeff(), 1e-6)
      << "rep = " << rep;
  }
}

// the soft ranks are wdm's; this checks the scale and seeds passed to them
TEST(tools_stats, pseudo_obs_with_a_scale_are_the_ranks_of_separated_values)
{
  Eigen::MatrixXd x(8, 1);
  x << 0.3, 0.1, 0.7, 0.3, 0.5, 0.3, 0.9, 0.2;
  for (const std::string ties : { "average", "random" }) {
    EXPECT_EQ(
      tools_stats::to_pseudo_obs(x, ties, Eigen::VectorXd(), { 5 }),
      tools_stats::to_pseudo_obs(
        x, ties, Eigen::VectorXd(), { 5 }, tools_stats::default_soft_scale()))
      << ties;
  }
}

TEST(tools_stats, pseudo_obs_with_a_scale_move_continuously)
{
  // a crowd within rounding: a shift far below the scale barely moves the ranks
  const Eigen::Index n = 400;
  Eigen::MatrixXd x(n, 1), y(n, 1);
  for (Eigen::Index i = 0; i < n; ++i) {
    const double v = static_cast<double>(i % 50) / 50.0;
    x(i, 0) = v + static_cast<double>((i % 7) - 3) * 1e-13;
    y(i, 0) = v + static_cast<double>((i % 5) - 2) * 1e-13;
  }
  const double s = tools_stats::default_soft_scale();
  const Eigen::VectorXd a =
    tools_stats::to_pseudo_obs(x, "random", Eigen::VectorXd(), { 5 }, s);
  const Eigen::VectorXd b =
    tools_stats::to_pseudo_obs(y, "random", Eigen::VectorXd(), { 5 }, s);
  EXPECT_LT((a - b).array().abs().maxCoeff(), 1e-6);
}

TEST(tools_stats, seeded_random_ties_differ_between_columns)
{
  // two columns tied in the same rows are not ordered alike
  Eigen::MatrixXd x(200, 2);
  for (Eigen::Index i = 0; i < x.rows(); ++i) {
    x(i, 0) = x(i, 1) = static_cast<double>(i % 4);
  }
  const Eigen::MatrixXd u =
    tools_stats::to_pseudo_obs(x, "random", Eigen::VectorXd(), { 1 });
  EXPECT_FALSE(u.col(0).isApprox(u.col(1)));
}

//! Moves every value by up to two units in the last place.
static Eigen::MatrixXd
add_rounding_noise(Eigen::MatrixXd u)
{
  const double eps = std::numeric_limits<double>::epsilon();
  for (Eigen::Index j = 0; j < u.cols(); ++j)
    for (Eigen::Index i = 0; i < u.rows(); ++i) {
      const auto step = static_cast<double>((3 * i + 7 * j) % 5 - 2);
      u(i, j) = std::min(u(i, j) * (1.0 + step * eps), 1.0);
    }
  return u;
}

TEST(discrete, tree_criteria_ignore_rounding_noise)
{
  auto u = Bicop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2.0))
             .simulate(500, true, { 3 });
  u = (u.array() * 7).ceil() / 7;
  const Eigen::MatrixXd noisy = add_rounding_noise(u);
  const Eigen::VectorXd weights = Eigen::VectorXd::LinSpaced(500, 0.5, 2.0);
  const double scale = tools_stats::tie_scale({ "c", "d" });

  for (const std::string criterion : { "tau", "rho", "hoeffd", "cxi" }) {
    for (const auto& w : { Eigen::VectorXd(), weights }) {
      auto crit = [&](const Eigen::MatrixXd& data, double by) {
        return tools_select::calculate_criterion(data, criterion, w, {}, by);
      };
      EXPECT_EQ(crit(u, scale), crit(u, 0.0)) << criterion;
      EXPECT_EQ(crit(noisy, scale), crit(u, 0.0)) << criterion;
      EXPECT_GT(std::fabs(crit(noisy, 0.0) - crit(u, 0.0)), 1e-3) << criterion;
    }
  }
}

TEST(discrete, itau_fit_ignores_rounding_noise)
{
  auto u = Bicop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2.0))
             .simulate(500, true, { 3 });
  Eigen::MatrixXd exact(u.rows(), 4);
  exact.leftCols(2) = (u.array() * 7).ceil() / 7;
  exact.rightCols(2) = (u.array() * 7).floor() / 7;
  const Eigen::MatrixXd noisy = add_rounding_noise(exact);

  FitControlsBicop controls(bicop_families::itau, "itau");
  for (const auto& types : std::vector<std::vector<std::string>>{
         { "d", "d" }, { "c", "d" }, { "d", "c" } }) {
    Bicop fit_exact, fit_noisy;
    fit_exact.set_var_types(types);
    fit_noisy.set_var_types(types);
    fit_exact.select(exact, controls);
    fit_noisy.select(noisy, controls);
    EXPECT_EQ(fit_noisy.get_family(), fit_exact.get_family());
    EXPECT_EQ(fit_noisy.get_rotation(), fit_exact.get_rotation());
    EXPECT_EQ(fit_noisy.get_parameters(), fit_exact.get_parameters());
    EXPECT_NEAR(fit_noisy.get_loglik(), fit_exact.get_loglik(), 1e-9);
  }
}

TEST(discrete, itau_fit_keeps_near_values_of_continuous_data)
{
  // values 1e-9 apart are different values if the variable is continuous
  auto u = Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.6))
             .simulate(500, true, { 3 });
  u.col(0) = (u.col(0).array() * 7).ceil() / 8 + 1e-9 * u.col(0).array();
  Bicop fit(BicopFamily::gaussian);
  fit.fit(u, FitControlsBicop({ BicopFamily::gaussian }, "itau"));
  const double tau = wdm::wdm(u, "tau")(0, 1);
  EXPECT_EQ(fit.get_parameters(), fit.tau_to_parameters(tau));
  const double tied = wdm::wdm(u, "tau", {}, true, {}, 1e-8)(0, 1);
  EXPECT_GT(std::fabs(tau - tied), 1e-3);
}

// h-functions of discrete variables tie only up to rounding, so the dependence
// in the higher trees must not depend on how rounding orders them
TEST(discrete, vine_selection_ignores_rounding_noise)
{
  const Eigen::Index n = 400, d = 4;
  Eigen::MatrixXd corr = Eigen::MatrixXd::Constant(d, d, 0.5);
  corr.diagonal().setOnes();
  Eigen::MatrixXd z = tools_stats::qnorm(tools_stats::simulate_uniform(
    static_cast<size_t>(n), static_cast<size_t>(d), false, { 5 }));
  z = z * corr.llt().matrixU();
  const Eigen::MatrixXd v = tools_stats::pnorm(z);
  Eigen::MatrixXd u(n, 2 * d);
  for (Eigen::Index j = 0; j < d; ++j) {
    const auto levels = static_cast<double>(4 + j);
    u.col(j) = (v.col(j).array() * levels).ceil() / levels;
    u.col(d + j) = (v.col(j).array() * levels).floor() / levels;
  }
  const Eigen::VectorXd weights = Eigen::VectorXd::LinSpaced(n, 0.5, 2.0);

  for (const std::string criterion : { "tau", "rho", "hoeffd" }) {
    FitControlsVinecop controls(bicop_families::itau, "itau");
    controls.set_tree_criterion(criterion);
    controls.set_preselect_families(false);
    auto select = [&](const Eigen::MatrixXd& data, const Eigen::VectorXd& w) {
      controls.set_weights(w);
      return Vinecop(data, RVineStructure(), { "d", "d", "d", "d" }, controls);
    };
    const Vinecop fit = select(u, weights);
    const Vinecop fit_noisy = select(add_rounding_noise(u), weights);
    const Vinecop fit_reversed =
      select(u.colwise().reverse(), weights.reverse());
    for (const auto& other : { fit_noisy, fit_reversed }) {
      EXPECT_EQ(other.get_matrix(), fit.get_matrix()) << criterion;
      EXPECT_EQ(other.get_all_families(), fit.get_all_families()) << criterion;
      EXPECT_NEAR(other.get_loglik(), fit.get_loglik(), 1e-6) << criterion;
    }
  }
}

TEST(discrete, with_var_types_round_trips_the_variable_types)
{
  auto u = Bicop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 3))
             .simulate(500, true, { 1 });
  Eigen::MatrixXd uu(u.rows(), 4);
  uu.col(0) = (u.col(0).array() * 8).ceil() / 8;
  uu.col(2) = (u.col(0).array() * 8).floor() / 8;
  uu.col(1) = (u.col(1).array() * 8).ceil() / 8;
  uu.col(3) = (u.col(1).array() * 8).floor() / 8;

  auto cont = Bicop();
  cont.select(u, FitControlsBicop({ BicopFamily::tll }));
  const std::vector<std::string> dd = { "d", "d" };

  // the declaration is the only difference, so the two are bit-identical
  auto declared = cont;
  declared.set_var_types(dd);
  auto viewed = cont.with_var_types(dd);
  EXPECT_EQ(viewed.get_var_types(), dd);
  EXPECT_EQ(viewed.pdf(uu), declared.pdf(uu));
  EXPECT_EQ(viewed.hfunc1(uu), declared.hfunc1(uu));
  EXPECT_EQ(viewed.hfunc2(uu), declared.hfunc2(uu));

  // and the source is left alone, which is what makes it a view rather than a
  // setter
  EXPECT_EQ(cont.get_var_types(), std::vector<std::string>({ "c", "c" }));

  // the default is the continuous case, so the two directions are inverse
  EXPECT_EQ(viewed.with_var_types().get_var_types(), cont.get_var_types());
  EXPECT_EQ(viewed.with_var_types().pdf(u), cont.pdf(u));
  EXPECT_EQ(declared.with_var_types(dd).get_var_types(), dd);

  EXPECT_ANY_THROW(cont.with_var_types({ "c" }));
  EXPECT_ANY_THROW(cont.with_var_types({ "c", "x" }));
}

}

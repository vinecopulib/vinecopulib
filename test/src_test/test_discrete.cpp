// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "include/test_utils.hpp"
#include "include/tll_test.hpp"
#include <boost/math/distributions/negative_binomial.hpp>
#include <cmath>
#include <wdm/eigen.hpp>

namespace test_discrete {

using namespace test_tll;
using test_utils::all_close;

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

// Independence has no parameters and `tll` a matrix of them, so an evaluation
// cannot take one row of parameters per observation.
TEST(discrete, families_without_a_row_of_parameters)
{
  const Eigen::MatrixXd u = sample(BicopFamily::clayton, 3.0, 200, 1);
  for (const Eigen::MatrixXd& x :
       { discretize(u, 5, 5), discretize(u, 5, 0), discretize(u, 0, 5) }) {
    Bicop indep(BicopFamily::indep);
    indep.set_var_types(var_types(x));
    EXPECT_LT((indep.pdf(x).array() - 1.0).abs().maxCoeff(), 1e-10);
    for (const Bicop& bicop : { indep, fit_tll(x) }) {
      for (const Eigen::VectorXd& values :
           { bicop.pdf(x), bicop.hfunc1(x), bicop.hfunc2(x) }) {
        EXPECT_TRUE(values.allFinite());
        EXPECT_GE(values.minCoeff(), 0.0);
      }
    }
  }
}

// Over the atoms of the first variable, the probabilities add up to the margin
// of the second one.
TEST(discrete, probabilities_add_up_over_the_atoms)
{
  // declared discrete after the fit, so that only the evaluation counts
  const Eigen::MatrixXd rho = Eigen::MatrixXd::Constant(1, 1, 0.6);
  const Bicop gauss(BicopFamily::gaussian, 0, rho);
  for (Bicop bicop : { gauss, fit_tll(gauss.simulate(2000, false, { 7 })) }) {
    for (double width : { 0.0, 0.05 }) { // of the atom of the second variable
      bicop.set_var_types({ "d", (width > 0.0) ? "d" : "c" });
      for (int k : { 2, 8, 32 }) {
        for (double u2 : { 0.1, 0.5, 0.9 }) {
          Eigen::MatrixXd atoms = Eigen::MatrixXd::Constant(k, 4, u2);
          atoms.col(0).setLinSpaced(1.0 / k, 1.0);
          atoms.col(2).setLinSpaced(0.0, 1.0 - 1.0 / k);
          atoms.col(3).array() -= width;
          EXPECT_NEAR(bicop.pdf(atoms).mean(), 1.0, 1e-6)
            << bicop.str() << k << " atoms, u2 = " << u2;
          EXPECT_NEAR(bicop.hfunc1(atoms).mean(), u2, 1e-6)
            << bicop.str() << k << " atoms, u2 = " << u2;
        }
      }
    }
  }
}

// The density of `tll` is linear within a cell of the grid, so its mean over an
// atom there is the value in the middle. A difference of distribution functions
// would lose half of the digits to such a small probability.
TEST(discrete, narrow_atoms_of_tll_have_the_density_in_their_middle)
{
  const double width = 1e-4;
  const Eigen::VectorXd g = grid_points(30);
  Bicop tll = fit_tll(sample(BicopFamily::gaussian, 0.7, 1000, 5));
  Eigen::MatrixXd atoms(27 * 27, 4);
  for (int k = 0; k < 27 * 27; ++k) {
    const double u1 = 0.5 * (g(k % 27 + 1) + g(k % 27 + 2));
    const double u2 = 0.5 * (g(k / 27 + 1) + g(k / 27 + 2));
    atoms.row(k) << u1, u2, u1, u2;
  }
  const Eigen::VectorXd density = tll.pdf(atoms.leftCols(2));
  atoms.leftCols(2).array() += width / 2.0;
  atoms.rightCols(2).array() -= width / 2.0;
  tll.set_var_types({ "d", "d" });
  EXPECT_TRUE(all_close(tll.pdf(atoms), density, 1e-10, 0.0));
}

// The latent sample enters the fit, and observations that repeat each other
// count once in the degrees of freedom, at the middle of their atom.
TEST(discrete, golden_tll_fits)
{
  const Eigen::MatrixXd u = sample(BicopFamily::gaussian, 0.5, 500, 5);
  const Bicop both = fit_tll(discretize(u, 20, 20));
  EXPECT_NEAR(both.get_npars(), 16.045794951210, 1e-6);
  EXPECT_NEAR(both.get_loglik(), 56.965152546591, 1e-6);
  const Bicop one = fit_tll(discretize(u, 5, 0));
  EXPECT_NEAR(one.get_npars(), 25.505034340389, 1e-6);
  EXPECT_NEAR(one.get_loglik(), 56.156048284147, 1e-6);
}

// A fit moves by about as little as its data: values that differ by rounding
// errors count as one, within an atom and among those of a continuous variable.
TEST(discrete, tll_fits_are_continuous_in_the_data)
{
  const Eigen::Index n = 3000;
  const Eigen::MatrixXd u = sample(BicopFamily::gaussian, 0.6, n, 3);
  Eigen::MatrixXd rounded = u;
  rounded.col(1) = ((200.0 * u.col(1).array()).floor() + 0.5) / 200.0;
  Eigen::MatrixXd crowded = u; // a quarter of the values, about 1e-11 apart
  for (Eigen::Index i = 0; i < n; i += 4) {
    const auto k = static_cast<double>(i);
    crowded(i, 1) = 1.0 - 9e-7 - 1e-11 * k * (1.0 + 0.5 * std::sin(k));
  }
  const auto check = [&](const Eigen::MatrixXd& x, double tol) {
    const Eigen::MatrixXd exact = discretize(x, 31, 0);
    const Bicop tll = fit_tll(exact);
    for (int seed = 1; seed <= 3; ++seed) {
      Eigen::MatrixXd noisy =
        tools_stats::simulate_uniform(n, 4, false, { seed });
      noisy = exact.array() * (1.0 + 1e-15 * (2.0 * noisy.array() - 1.0));
      noisy = noisy.cwiseMin(1.0);
      noisy.col(3) = noisy.col(1);
      const Bicop other = fit_tll(noisy);
      EXPECT_TRUE(
        all_close(other.get_parameters(), tll.get_parameters(), 0.0, tol));
      EXPECT_NEAR(other.get_npars(), tll.get_npars(), 10.0 * tol);
    }
  };
  check(u, 1e-10);
  check(rounded, 1e-10);
  check(crowded, 1e-6);
}

TEST(discrete, with_var_types_round_trips_the_variable_types)
{
  const Eigen::MatrixXd u = sample(BicopFamily::clayton, 3.0, 500, 1);
  const Eigen::MatrixXd uu = discretize(u, 8, 8);
  const Bicop cont = fit_tll(u);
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

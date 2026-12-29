// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "include/parbicop_test.hpp"
#include "include/r_parity.hpp"
#include "include/test_utils.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <vinecopulib/misc/tools_constants.hpp>

namespace test_bicop_parametric {
using namespace vinecopulib;
using namespace tools_stl;
const std::vector<int> rotations = { 0, 90, 180, 270 };
using test_utils::all_close;

// Test that the serialization works
TEST_P(ParBicopTest, bicop_serialization_is_correct)
{

  test_r_parity::RTempDir dir;
  bicop_.to_file(dir.file("bicop.json"));
  Bicop pc(dir.file("bicop.json"));

  EXPECT_EQ(bicop_.get_rotation(), pc.get_rotation());
  EXPECT_EQ(bicop_.get_family_name(), pc.get_family_name());
  EXPECT_EQ(bicop_.get_var_types(), pc.get_var_types());
  EXPECT_EQ(bicop_.get_npars(), pc.get_npars());
  ASSERT_TRUE(
    all_close(bicop_.get_parameters(), pc.get_parameters(), 1e-4, 1e-4));
}

// Test if the C++ implementation of the basic methods is correct
TEST_P(ParBicopTest, parametric_bicop_is_correct)
{
  if (needs_check_) {
    SKIP_WITHOUT_RSCRIPT();
    test_r_parity::RTempDir dir;
    dir.run(TEST_BICOP,
            std::to_string(get_n()) + " " + std::to_string(get_family()) + " " +
              std::to_string(get_par()) + " " + std::to_string(get_par2()));

    int n = get_n();

    Eigen::MatrixXd results = tools_eigen::read_matxd(dir.file("temp").c_str());

    auto absdiff = fabs(bicop_.get_tau() - results(0, 0));
    ASSERT_TRUE(absdiff < 1e-2) << bicop_.str();

    // check Blomqvist's beta against VineCopula
    absdiff = fabs(bicop_.get_beta() - results(0, 9));
    ASSERT_TRUE(absdiff < 1e-2) << bicop_.str();

    // check the two diagonal tail dependence coefficients against VineCopula
    // (VineCopula only reports the lower/upper, i.e. diagonal, corners)
    Eigen::MatrixXd taildep = bicop_.get_taildep();
    ASSERT_TRUE(fabs(taildep(0, 0) - results(0, 10)) < 1e-2) << bicop_.str();
    ASSERT_TRUE(fabs(taildep(1, 1) - results(0, 11)) < 1e-2) << bicop_.str();

    // Get u-data
    Eigen::MatrixXd u = results.block(0, 1, n, 2);

    // evaluate pdf in C++
    Eigen::VectorXd f = bicop_.pdf(u);
    // assert approximate equality
    ASSERT_TRUE(all_close(f, results.block(0, 3, n, 1), 1e-4, 1e-4))
      << bicop_.str();

    // evaluate cdf in C++
    f = bicop_.cdf(u);
    // assert approximate equality
    ASSERT_TRUE(all_close(f, results.block(0, 4, n, 1), 1e-4, 1e-4))
      << bicop_.str();

    // evaluate hfunc1 in C++
    f = bicop_.hfunc1(u);
    // assert approximate equality
    ASSERT_TRUE(all_close(f, results.block(0, 5, n, 1), 1e-4, 1e-4))
      << bicop_.str();

    // evaluate hfunc2 in C++
    f = bicop_.hfunc2(u);
    // assert approximate equality
    ASSERT_TRUE(all_close(f, results.block(0, 6, n, 1), 1e-4, 1e-4))
      << bicop_.str();

    // evaluate hinv1 in C++
    f = bicop_.hinv1(u);
    // assert approximate equality
    ASSERT_TRUE(all_close(f, results.block(0, 7, n, 1), 1e-4, 1e-4))
      << bicop_.str();

    // evaluate hinv2 in C++
    f = bicop_.hinv2(u);
    // assert approximate equality
    ASSERT_TRUE(all_close(f, results.block(0, 8, n, 1), 1e-4, 1e-4))
      << bicop_.str();

    u(0, 0) = std::numeric_limits<double>::quiet_NaN();
    u(1, 1) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_NO_THROW(bicop_.pdf(u.block(0, 0, 10, 2))) << bicop_.str();
    EXPECT_TRUE(bicop_.pdf(u.block(0, 0, 1, 2)).array().isNaN()(0))
      << bicop_.str();
    EXPECT_NO_THROW(bicop_.cdf(u.block(0, 0, 10, 2))) << bicop_.str();
    EXPECT_TRUE(bicop_.cdf(u.block(0, 0, 1, 2)).array().isNaN()(0))
      << bicop_.str();
    EXPECT_NO_THROW(bicop_.hfunc1(u.block(0, 0, 10, 2))) << bicop_.str();
    EXPECT_TRUE(bicop_.hfunc1(u.block(0, 0, 1, 2)).array().isNaN()(0))
      << bicop_.str();
    EXPECT_NO_THROW(bicop_.hinv1(u.block(0, 0, 10, 2))) << bicop_.str();
    EXPECT_TRUE(bicop_.hinv1(u.block(0, 0, 1, 2)).array().isNaN()(0))
      << bicop_.str();
    EXPECT_NO_THROW(bicop_.hfunc2(u.block(0, 0, 10, 2))) << bicop_.str();
    EXPECT_TRUE(bicop_.hfunc2(u.block(0, 0, 1, 2)).array().isNaN()(0))
      << bicop_.str();
    EXPECT_NO_THROW(bicop_.hinv2(u.block(0, 0, 10, 2))) << bicop_.str();
    EXPECT_TRUE(bicop_.hinv2(u.block(0, 0, 1, 2)).array().isNaN()(0))
      << bicop_.str();
    EXPECT_NO_THROW(bicop_.loglik(u.block(0, 0, 10, 2))) << bicop_.str();
    EXPECT_ANY_THROW(bicop_.loglik());
    EXPECT_ANY_THROW(bicop_.aic());
    EXPECT_ANY_THROW(bicop_.bic());
    EXPECT_ANY_THROW(bicop_.mbic());
    EXPECT_NO_THROW(bicop_.simulate(10, true, { 1 }));
    EXPECT_NO_THROW(bicop_.str());
    if ((bicop_.get_parameters().size() > 1) &&
        (bicop_.get_family() != BicopFamily::student)) {
      EXPECT_ANY_THROW(bicop_.tau_to_parameters(0.5));
    } else if (bicop_.get_parameters().size() == 1) {
      EXPECT_NO_THROW(bicop_.tau_to_parameters(1));
    }
  }
}

// Test if the C++ implementation of select method using the mle is correct
TEST_P(ParBicopTest, bicop_select_mle_bic_is_correct)
{
  std::vector<int> positive_rotations = { 0, 180 };
  auto true_family = bicop_.get_family_name();
  auto true_rotation = bicop_.get_rotation();
  FitControlsBicop controls(
    { BicopFamily::indep, BicopFamily::gaussian, bicop_.get_family() },
    "mle",
    "quadratic",
    1.0,
    30,
    "bic");

  if (needs_check_) {
    auto data = bicop_.simulate(get_n(), false, { 1 });
    auto bicop = Bicop(data, controls);
    EXPECT_NEAR(bicop.loglik(data),
                bicop.get_loglik(),
                1e-12 * std::fabs(bicop.get_loglik()))
      << bicop_.str();

    EXPECT_NO_THROW(bicop.loglik());
    EXPECT_NO_THROW(bicop.aic());
    EXPECT_NO_THROW(bicop.bic());
    EXPECT_NO_THROW(bicop.mbic());

    auto selected_family = bicop.get_family_name();
    EXPECT_EQ(selected_family, true_family)
      << bicop_.str() << std::endl
      << bicop.bic(data) << " " << bicop_.bic(data);

    if (is_member(bicop_.get_family(), bicop_families::bb)) {
      int rot_sel = bicop.get_rotation();
      if (is_member(true_rotation, positive_rotations)) {
        EXPECT_TRUE(is_member(rot_sel, positive_rotations));
      } else {
        EXPECT_FALSE(is_member(rot_sel, positive_rotations));
      }
    } else {
      EXPECT_EQ(bicop.get_rotation(), true_rotation)
        << bicop_.str() << std::endl
        << bicop.bic(data) << " " << bicop_.bic(data);
    }
  }
}

// The fit is a maximum: no worse than the true parameters, and the gradient
// of the average log-likelihood (in parameters scaled to the unit interval)
// is zero, or points out of the box at a bound.
TEST_P(ParBicopTest, mle_is_a_maximum)
{
  if (!needs_check_ || bicop_.get_family() == BicopFamily::indep) {
    return;
  }
  auto u = bicop_.simulate(1000, false, { 2 });
  Bicop fitted(bicop_.get_family(), bicop_.get_rotation());
  fitted.fit(u, FitControlsBicop({ bicop_.get_family() }, "mle"));
  EXPECT_GE(fitted.get_loglik(), bicop_.loglik(u) - 1e-8) << fitted.str();

  Eigen::VectorXd par = fitted.get_parameters();
  Eigen::VectorXd lb = fitted.get_parameters_lower_bounds();
  Eigen::VectorXd ub = fitted.get_parameters_upper_bounds();
  Eigen::VectorXd gradient = fitted.gradient(u);
  for (Eigen::Index k = 0; k < par.size(); ++k) {
    double gz = gradient(k) * (ub(k) - lb(k));
    if (par(k) == lb(k)) {
      EXPECT_LT(gz, 1e-4) << fitted.str();
    } else if (par(k) == ub(k)) {
      EXPECT_GT(gz, -1e-4) << fitted.str();
    } else {
      EXPECT_LT(std::fabs(gz), 1e-4) << fitted.str();
    }
  }
}

// Test if the C++ implementation of select method using itau is correct
TEST_P(ParBicopTest, bicop_select_itau_bic_is_correct)
{
  if (is_member(bicop_.get_family(), bicop_families::itau)) {
    auto true_family = bicop_.get_family_name();
    auto true_rotation = bicop_.get_rotation();
    FitControlsBicop controls(
      { BicopFamily::indep, BicopFamily::gaussian, bicop_.get_family() },
      "itau",
      "quadratic",
      1.0,
      30,
      "bic");

    if (needs_check_) {
      auto data = bicop_.simulate(get_n(), false, { 1 });
      auto bicop = Bicop(data, controls);
      auto selected_family = bicop.get_family_name();
      EXPECT_EQ(selected_family, true_family)
        << bicop.bic(data) << " " << bicop_.bic(data);
      EXPECT_EQ(bicop.get_rotation(), true_rotation)
        << bicop_.str() << std::endl
        << bicop.bic(data) << " " << bicop_.bic(data);
    }
  }
}

// Test that per-row-parameter evaluation matches a row-by-row loop over
// single-parameter Bicop objects (the unchanged, state-based path).
TEST_P(ParBicopTest, per_row_parameters_match_loop)
{
  if (!needs_check_)
    return;
  // per-row parameters are meaningless for the parameterless independence
  // copula
  if (bicop_.get_parameters().size() == 0)
    return;

  auto family = bicop_.get_family();
  auto rotation = bicop_.get_rotation();
  auto var_types = bicop_.get_var_types();
  Eigen::Index n = 100;
  // fixed seeds keep the test deterministic across runs and platforms
  Eigen::MatrixXd u =
    bicop_.simulate(static_cast<size_t>(n), false, { 1, 2, 3, 4, 5 });

  // build n distinct, in-bounds parameter sets (one per row)
  Eigen::VectorXd lb = bicop_.get_parameters_lower_bounds();
  Eigen::VectorXd ub = bicop_.get_parameters_upper_bounds();
  Eigen::Index p = lb.size();
  Eigen::VectorXd a = lb + 0.2 * (ub - lb);
  Eigen::VectorXd c = lb + 0.6 * (ub - lb);
  Eigen::MatrixXd P(n, p);
  for (Eigen::Index i = 0; i < n; ++i) {
    double w = static_cast<double>(i % 5) / 4.0;
    P.row(i) = ((1 - w) * a + w * c).transpose();
  }

  // ground truth: loop over single-parameter Bicops (state-based path)
  Eigen::VectorXd ref_pdf(n), ref_cdf(n), ref_h1(n), ref_h2(n), ref_i1(n),
    ref_i2(n);
  for (Eigen::Index i = 0; i < n; ++i) {
    Bicop bi(family, rotation, P.row(i).transpose().eval(), var_types);
    Eigen::MatrixXd ui = u.row(i);
    ref_pdf(i) = bi.pdf(ui)(0);
    ref_cdf(i) = bi.cdf(ui)(0);
    ref_h1(i) = bi.hfunc1(ui)(0);
    ref_h2(i) = bi.hfunc2(ui)(0);
    ref_i1(i) = bi.hinv1(ui)(0);
    ref_i2(i) = bi.hinv2(ui)(0);
  }

  ASSERT_TRUE(all_close(bicop_.pdf(u, P), ref_pdf)) << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.cdf(u, P), ref_cdf)) << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hfunc1(u, P), ref_h1)) << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hfunc2(u, P), ref_h2)) << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hinv1(u, P), ref_i1)) << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hinv2(u, P), ref_i2)) << bicop_.str();

  // loglik matches the (NaN-ignoring) sum of the looped log-densities
  double ref_ll = 0.0;
  for (Eigen::Index i = 0; i < n; ++i) {
    double lp = std::log(ref_pdf(i));
    if (!(std::isnan)(lp))
      ref_ll += lp;
  }
  ASSERT_NEAR(bicop_.loglik(u, P, 1), ref_ll, 1e-8 * (1.0 + std::abs(ref_ll)))
    << bicop_.str();

  // threading parity (results must not depend on num_threads)
  ASSERT_TRUE(all_close(bicop_.pdf(u, P, 3), bicop_.pdf(u, P, 1), 1e-12, 1e-12))
    << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.cdf(u, P, 3), bicop_.cdf(u, P, 1), 1e-12, 1e-12))
    << bicop_.str();
  ASSERT_TRUE(
    all_close(bicop_.hfunc2(u, P, 3), bicop_.hfunc2(u, P, 1), 1e-12, 1e-12))
    << bicop_.str();
  ASSERT_TRUE(
    all_close(bicop_.hinv1(u, P, 3), bicop_.hinv1(u, P, 1), 1e-12, 1e-12))
    << bicop_.str();

  // a single parameter set per row (broadcast) matches the single-arg path
  Eigen::MatrixXd Pb = bicop_.get_parameters().transpose().replicate(n, 1);
  ASSERT_TRUE(all_close(bicop_.pdf(u, Pb), bicop_.pdf(u))) << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.cdf(u, Pb), bicop_.cdf(u))) << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hfunc1(u, Pb), bicop_.hfunc1(u)))
    << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hfunc2(u, Pb), bicop_.hfunc2(u)))
    << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hinv1(u, Pb), bicop_.hinv1(u))) << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hinv2(u, Pb), bicop_.hinv2(u))) << bicop_.str();

  // validation errors
  EXPECT_ANY_THROW(bicop_.pdf(u, P.topRows(n - 1))); // wrong number of rows
  {
    Eigen::MatrixXd Pbad(n, p + 1);
    Pbad.leftCols(p) = P;
    Pbad.col(p).setConstant(0.5);
    EXPECT_ANY_THROW(bicop_.pdf(u, Pbad)); // wrong number of columns
  }
  {
    Eigen::MatrixXd Pnan = P;
    Pnan(0, 0) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_ANY_THROW(bicop_.pdf(u, Pnan)); // NaN parameter
  }
  {
    Eigen::MatrixXd Poob = P;
    Poob(0, 0) = lb(0) - 1.0;              // below the lower bound
    EXPECT_ANY_THROW(bicop_.pdf(u, Poob)); // out-of-bounds parameter
  }

  // discrete parity: per-row parameters through the discrete density,
  // h-function and h-inverse code paths (pdf_c_d / pdf_d_d, the discrete
  // h-functions, and the numeric h-inverses) for all combinations of
  // discrete/continuous variables.
  {
    Eigen::MatrixXd u4(n, 4);
    u4.leftCols(2) = u;
    u4.rightCols(2) = (u.array() * 0.9).matrix(); // left limits below the cdf
    const std::vector<std::vector<std::string>> var_type_sets = {
      { "d", "d" }, { "c", "d" }, { "d", "c" }
    };
    for (const auto& vt : var_type_sets) {
      Bicop disc = bicop_;
      disc.set_var_types(vt);
      Eigen::VectorXd r_pdf(n), r_h1(n), r_h2(n), r_i1(n), r_i2(n);
      for (Eigen::Index i = 0; i < n; ++i) {
        Bicop bi(family, rotation, P.row(i).transpose().eval(), vt);
        Eigen::MatrixXd u4i = u4.row(i);
        r_pdf(i) = bi.pdf(u4i)(0);
        r_h1(i) = bi.hfunc1(u4i)(0);
        r_h2(i) = bi.hfunc2(u4i)(0);
        r_i1(i) = bi.hinv1(u4i)(0);
        r_i2(i) = bi.hinv2(u4i)(0);
      }
      ASSERT_TRUE(all_close(disc.pdf(u4, P), r_pdf)) << disc.str();
      ASSERT_TRUE(all_close(disc.hfunc1(u4, P), r_h1)) << disc.str();
      ASSERT_TRUE(all_close(disc.hfunc2(u4, P), r_h2)) << disc.str();
      ASSERT_TRUE(all_close(disc.hinv1(u4, P), r_i1)) << disc.str();
      ASSERT_TRUE(all_close(disc.hinv2(u4, P), r_i2)) << disc.str();
    }
  }

  // when the conditioning variable is continuous, the h-inverse strips the
  // discrete companion column and must reproduce the purely-continuous result
  // (the discrete left-limit provably cannot enter the conditional quantile).
  {
    Eigen::MatrixXd u4(n, 4);
    u4.leftCols(2) = u;
    u4.rightCols(2) = (u.array() * 0.9).matrix();
    Bicop dc = bicop_;
    dc.set_var_types({ "d", "c" }); // hinv2 conditions on the continuous var 2
    Bicop cd = bicop_;
    cd.set_var_types({ "c", "d" }); // hinv1 conditions on the continuous var 1
    ASSERT_TRUE(all_close(dc.hinv2(u4, P), bicop_.hinv2(u, P), 0.0, 1e-12))
      << bicop_.str();
    ASSERT_TRUE(all_close(cd.hinv1(u4, P), bicop_.hinv1(u, P), 0.0, 1e-12))
      << bicop_.str();
  }

  // the h-inverse inverts its own h-function (continuous round-trip):
  // hfunc1(u1, hinv1(u1, w)) == w and hfunc2(hinv2(w, u2), u2) == w
  {
    Eigen::MatrixXd u1inv = u;
    u1inv.col(1) = bicop_.hinv1(u, P);
    ASSERT_TRUE(all_close(bicop_.hfunc1(u1inv, P), u.col(1), 1e-5, 1e-5))
      << bicop_.str();
    Eigen::MatrixXd u2inv = u;
    u2inv.col(0) = bicop_.hinv2(u, P);
    ASSERT_TRUE(all_close(bicop_.hfunc2(u2inv, P), u.col(0), 1e-5, 1e-5))
      << bicop_.str();
  }
}

// Simulation with one parameter set per observation: the sample is the
// inverse Rosenblatt transform of the same uniforms the fixed-parameter
// overload would draw, evaluated at each observation's own parameters.
TEST_P(ParBicopTest, simulate_per_row_parameters_match_loop)
{
  if (!needs_check_)
    return;
  if (bicop_.get_parameters().size() == 0)
    return;

  auto family = bicop_.get_family();
  auto rotation = bicop_.get_rotation();
  auto var_types = bicop_.get_var_types();
  Eigen::Index n = 200;
  const std::vector<int> seeds = { 7, 8, 9 };

  Eigen::VectorXd lb = bicop_.get_parameters_lower_bounds();
  Eigen::VectorXd ub = bicop_.get_parameters_upper_bounds();
  Eigen::Index p = lb.size();
  Eigen::VectorXd a = lb + 0.2 * (ub - lb);
  Eigen::VectorXd c = lb + 0.6 * (ub - lb);
  Eigen::MatrixXd P(n, p);
  for (Eigen::Index i = 0; i < n; ++i) {
    double w = static_cast<double>(i % 5) / 4.0;
    P.row(i) = ((1 - w) * a + w * c).transpose();
  }

  Eigen::MatrixXd sim = bicop_.simulate(P, false, seeds);
  ASSERT_EQ(sim.rows(), n);
  ASSERT_EQ(sim.cols(), 2);

  // the uniforms come from the same stream as in the fixed-parameter overload
  Eigen::MatrixXd u =
    tools_stats::simulate_uniform(static_cast<size_t>(n), 2, false, seeds);
  ASSERT_TRUE(all_close(sim.col(0), u.col(0), 0.0, 0.0)) << bicop_.str();

  // ground truth: loop over single-parameter Bicops
  Eigen::VectorXd ref(n);
  for (Eigen::Index i = 0; i < n; ++i) {
    Bicop bi(family, rotation, P.row(i).transpose().eval(), var_types);
    ref(i) = bi.hinv1(u.row(i).eval())(0);
  }
  ASSERT_TRUE(all_close(sim.col(1), ref)) << bicop_.str();
  ASSERT_TRUE(all_close(sim.col(1), bicop_.hinv1(u, P), 0.0, 0.0))
    << bicop_.str();

  // threading parity (results must not depend on num_threads)
  ASSERT_TRUE(all_close(bicop_.simulate(P, false, seeds, 3), sim, 1e-12, 1e-12))
    << bicop_.str();

  // broadcasting the stored parameters reproduces the fixed-parameter overload;
  // the uniforms are identical, the h-inverse only up to floating-point error
  // (the leaves take a different branch for a single parameter row)
  {
    Eigen::MatrixXd Pb = bicop_.get_parameters().transpose().replicate(n, 1);
    Eigen::MatrixXd s_par = bicop_.simulate(Pb, false, seeds);
    Eigen::MatrixXd s_fix =
      bicop_.simulate(static_cast<size_t>(n), false, seeds);
    ASSERT_TRUE(all_close(s_par.col(0), s_fix.col(0), 0.0, 0.0))
      << bicop_.str();
    ASSERT_TRUE(all_close(s_par.col(1), s_fix.col(1), 1e-8, 1e-8))
      << bicop_.str();
  }

  // quasi-random numbers take the same path
  {
    const std::vector<int> qseeds = { 1, 2, 3 };
    Eigen::MatrixXd sq = bicop_.simulate(P, true, qseeds);
    Eigen::MatrixXd uq =
      tools_stats::simulate_uniform(static_cast<size_t>(n), 2, true, qseeds);
    ASSERT_TRUE(all_close(sq.col(0), uq.col(0), 0.0, 0.0)) << bicop_.str();
    ASSERT_TRUE(all_close(sq.col(1), bicop_.hinv1(uq, P), 0.0, 0.0))
      << bicop_.str();
  }

  // discrete variable types still yield the latent continuous sample
  {
    const std::vector<std::vector<std::string>> var_type_sets = {
      { "d", "d" }, { "c", "d" }, { "d", "c" }
    };
    for (const auto& vt : var_type_sets) {
      Bicop disc = bicop_;
      disc.set_var_types(vt);
      ASSERT_TRUE(all_close(disc.simulate(P, false, seeds), sim, 0.0, 0.0))
        << disc.str();
    }
  }

  // validation errors
  EXPECT_ANY_THROW(bicop_.simulate(P.topRows(0).eval())); // no rows
  {
    Eigen::MatrixXd Pbad(n, p + 1);
    Pbad.leftCols(p) = P;
    Pbad.col(p).setConstant(0.5);
    EXPECT_ANY_THROW(bicop_.simulate(Pbad)); // wrong number of columns
  }
  {
    Eigen::MatrixXd Pnan = P;
    Pnan(0, 0) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_ANY_THROW(bicop_.simulate(Pnan)); // NaN parameter
  }
  {
    Eigen::MatrixXd Poob = P;
    Poob(0, 0) = lb(0) - 1.0;
    EXPECT_ANY_THROW(bicop_.simulate(Poob)); // out-of-bounds parameter
  }
}

// Analytic (or fallback) derivatives must match central finite differences
// of the public (rotation-aware) pdf/hfunc1/hfunc2. This validates both the
// derivative formulas and the facade's rotation chain rule; second-order
// selectors are checked against finite differences of the analytic first
// derivatives, in both component orders (a Schwarz-symmetry check).
TEST_P(ParBicopTest, derivatives_match_finite_differences)
{
  if (!needs_check_)
    return;

  auto family = bicop_.get_family();
  auto rotation = bicop_.get_rotation();

  // deterministic interior grid (derivatives explode at the boundary)
  const Eigen::Index m = 9;
  Eigen::MatrixXd u(m * m, 2);
  for (Eigen::Index i = 0; i < m; ++i) {
    for (Eigen::Index j = 0; j < m; ++j) {
      u(i * m + j, 0) = 0.05 + 0.1 * static_cast<double>(i);
      u(i * m + j, 1) = 0.05 + 0.1 * static_cast<double>(j);
    }
  }

  // keep parameters strictly inside the bounds so that the central
  // finite-difference reference never degrades to a one-sided difference
  // (0 x 0 matrices for the independence copula can't be mapped to vectors)
  const Eigen::Index p = bicop_.get_parameters().size();
  Eigen::VectorXd par(p), lb(p), ub(p);
  if (p > 0) {
    par = bicop_.get_parameters();
    lb = bicop_.get_parameters_lower_bounds();
    ub = bicop_.get_parameters_upper_bounds();
    for (Eigen::Index k = 0; k < p; ++k) {
      par(k) = std::min(std::max(par(k), lb(k) + 1e-2), ub(k) - 1e-2);
    }
  }
  Bicop cop(family, rotation, par);

  // finite-difference helpers on the public (rotated) methods
  auto fd_par = [&](const std::function<Eigen::VectorXd(const Bicop&)>& eval,
                    Eigen::Index k) {
    Eigen::VectorXd par_p = par, par_m = par;
    double h = 1e-4 * std::max(1.0, std::abs(par(k)));
    par_p(k) = par(k) + h;
    par_m(k) = par(k) - h;
    Bicop cop_p(family, rotation, par_p);
    Bicop cop_m(family, rotation, par_m);
    return ((eval(cop_p) - eval(cop_m)) / (2 * h)).eval();
  };
  auto fd_u = [&](const std::function<Eigen::VectorXd(
                    const Bicop&, const Eigen::MatrixXd&)>& eval,
                  Eigen::Index col) {
    Eigen::MatrixXd u_p = u, u_m = u;
    u_p.col(col).array() += 1e-5;
    u_m.col(col).array() -= 1e-5;
    return ((eval(cop, u_p) - eval(cop, u_m)) / 2e-5).eval();
  };

  // all first-order components: parameters, then u1, u2
  std::vector<std::string> comps;
  for (Eigen::Index k = 0; k < p; ++k) {
    comps.push_back("par" + std::to_string(k + 1));
  }
  comps.emplace_back("u1");
  comps.emplace_back("u2");

  auto fd_first = [&](const std::string& method, const std::string& comp) {
    auto eval = [&method](const Bicop& b,
                          const Eigen::MatrixXd& uu) -> Eigen::VectorXd {
      if (method == "pdf")
        return b.pdf(uu);
      if (method == "hfunc1")
        return b.hfunc1(uu);
      return b.hfunc2(uu);
    };
    if (comp == "u1")
      return fd_u(eval, 0);
    if (comp == "u2")
      return fd_u(eval, 1);
    Eigen::Index k = std::stoi(comp.substr(3)) - 1;
    return fd_par([&](const Bicop& b) { return eval(b, u); }, k);
  };
  auto eval_first = [&](const Bicop& b,
                        const Eigen::MatrixXd& uu,
                        const std::string& method,
                        const std::string& comp) -> Eigen::VectorXd {
    if (method == "pdf")
      return b.pdf_deriv(uu, comp);
    if (method == "hfunc1")
      return b.hfunc1_deriv(uu, comp);
    return b.hfunc2_deriv(uu, comp);
  };

  // first order: analytic vs finite differences of the public methods
  for (const std::string method : { "pdf", "hfunc1", "hfunc2" }) {
    for (const auto& comp : comps) {
      ASSERT_TRUE(all_close(
        eval_first(cop, u, method, comp), fd_first(method, comp), 1e-3, 1e-3))
        << cop.str() << "method: " << method << ", deriv: " << comp;
    }
  }

  // second order: analytic vs finite differences of the analytic first
  // derivatives, differencing each component of the pair in turn
  auto check_second = [&](const std::string& method) {
    for (const auto& c1 : comps) {
      for (const auto& c2 : comps) {
        Eigen::VectorXd ref;
        if (c2 == "u1" || c2 == "u2") {
          Eigen::Index col = (c2 == "u1") ? 0 : 1;
          ref = fd_u(
            [&](const Bicop& b, const Eigen::MatrixXd& uu) {
              return eval_first(b, uu, method, c1);
            },
            col);
        } else {
          Eigen::Index k = std::stoi(c2.substr(3)) - 1;
          ref = fd_par(
            [&](const Bicop& b) { return eval_first(b, u, method, c1); }, k);
        }
        Eigen::VectorXd val;
        if (method == "pdf") {
          val = cop.pdf_deriv2(u, c1 + c2);
        } else if (method == "hfunc1") {
          val = cop.hfunc1_deriv2(u, c1 + c2);
        } else {
          val = cop.hfunc2_deriv2(u, c1 + c2);
        }
        ASSERT_TRUE(all_close(val, ref, 5e-3, 5e-3))
          << cop.str() << "method: " << method << ", deriv: " << c1 + c2;
      }
    }
  };
  check_second("pdf");
  check_second("hfunc1");
  check_second("hfunc2");

  // log-density derivatives: quotient-rule identity against pdf derivatives
  Eigen::ArrayXd c = cop.pdf(u).array();
  for (const auto& comp : comps) {
    Eigen::VectorXd ref = (cop.pdf_deriv(u, comp).array() / c).matrix();
    ASSERT_TRUE(all_close(cop.logpdf_deriv(u, comp), ref, 1e-6, 1e-6))
      << cop.str() << "logpdf deriv: " << comp;
  }
  if (p > 0) {
    Eigen::ArrayXd c_1 = cop.pdf_deriv(u, "par1").array();
    Eigen::VectorXd ref =
      (cop.pdf_deriv2(u, "par1par1").array() / c - (c_1 / c).square()).matrix();
    ASSERT_TRUE(all_close(cop.logpdf_deriv2(u, "par1par1"), ref, 1e-6, 1e-6))
      << cop.str();
  }

  // NaN propagation without throwing
  Eigen::MatrixXd u_nan = u.topRows(5);
  u_nan(0, 0) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_NO_THROW(cop.pdf_deriv(u_nan, "u1")) << cop.str();
  EXPECT_TRUE(cop.pdf_deriv(u_nan.topRows(1), "u1").array().isNaN()(0))
    << cop.str();
}

// Per-row-parameter derivative overloads must match a loop over
// single-parameter-set copulas, be independent of the number of threads,
// and reduce to the stored-parameter path under broadcasting.
TEST_P(ParBicopTest, derivatives_per_row_parameters_match_loop)
{
  if (!needs_check_)
    return;
  if (bicop_.get_parameters().size() == 0)
    return;

  auto family = bicop_.get_family();
  auto rotation = bicop_.get_rotation();
  Eigen::Index n = 50;
  Eigen::MatrixXd u =
    bicop_.simulate(static_cast<size_t>(n), false, { 1, 2, 3, 4, 5 });

  Eigen::VectorXd lb = bicop_.get_parameters_lower_bounds();
  Eigen::VectorXd ub = bicop_.get_parameters_upper_bounds();
  Eigen::Index p = lb.size();
  Eigen::VectorXd a = lb + 0.2 * (ub - lb);
  Eigen::VectorXd c = lb + 0.6 * (ub - lb);
  Eigen::MatrixXd P(n, p);
  for (Eigen::Index i = 0; i < n; ++i) {
    double w = static_cast<double>(i % 5) / 4.0;
    P.row(i) = ((1 - w) * a + w * c).transpose();
  }

  const std::vector<std::string> derivs1 = { "par1", "u1", "u2" };
  const std::vector<std::string> derivs2 = { "par1par1", "par1u1", "u1u2" };
  for (const auto& d : derivs1) {
    Eigen::VectorXd r_pdf(n), r_h1(n), r_h2(n), r_lpdf(n);
    for (Eigen::Index i = 0; i < n; ++i) {
      Bicop bi(family, rotation, P.row(i).transpose().eval());
      Eigen::MatrixXd ui = u.row(i);
      r_pdf(i) = bi.pdf_deriv(ui, d)(0);
      r_h1(i) = bi.hfunc1_deriv(ui, d)(0);
      r_h2(i) = bi.hfunc2_deriv(ui, d)(0);
      r_lpdf(i) = bi.logpdf_deriv(ui, d)(0);
    }
    ASSERT_TRUE(all_close(bicop_.pdf_deriv(u, d, P), r_pdf))
      << bicop_.str() << "deriv: " << d;
    ASSERT_TRUE(all_close(bicop_.hfunc1_deriv(u, d, P), r_h1))
      << bicop_.str() << "deriv: " << d;
    ASSERT_TRUE(all_close(bicop_.hfunc2_deriv(u, d, P), r_h2))
      << bicop_.str() << "deriv: " << d;
    ASSERT_TRUE(all_close(bicop_.logpdf_deriv(u, d, P), r_lpdf))
      << bicop_.str() << "deriv: " << d;
  }
  for (const auto& d : derivs2) {
    Eigen::VectorXd r_pdf(n);
    for (Eigen::Index i = 0; i < n; ++i) {
      Bicop bi(family, rotation, P.row(i).transpose().eval());
      r_pdf(i) = bi.pdf_deriv2(u.row(i), d)(0);
    }
    // looser tolerance: the broadcast and per-row leaves may take different
    // (equivalent) evaluation paths, and nested finite differencing of the
    // fallback amplifies the resulting machine-precision noise
    ASSERT_TRUE(all_close(bicop_.pdf_deriv2(u, d, P), r_pdf, 1e-5, 1e-5))
      << bicop_.str() << "deriv: " << d;
  }

  // threading parity
  ASSERT_TRUE(all_close(bicop_.pdf_deriv(u, "par1", P, 3),
                        bicop_.pdf_deriv(u, "par1", P, 1),
                        1e-12,
                        1e-12))
    << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hfunc1_deriv2(u, "par1u1", P, 3),
                        bicop_.hfunc1_deriv2(u, "par1u1", P, 1),
                        1e-12,
                        1e-12))
    << bicop_.str();

  // broadcasting a single parameter set matches the stored-parameter path
  Eigen::MatrixXd Pb = bicop_.get_parameters().transpose().replicate(n, 1);
  ASSERT_TRUE(
    all_close(bicop_.pdf_deriv(u, "u1", Pb), bicop_.pdf_deriv(u, "u1")))
    << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hfunc2_deriv(u, "par1", Pb),
                        bicop_.hfunc2_deriv(u, "par1")))
    << bicop_.str();

  // validation errors propagate through format_parameters
  EXPECT_ANY_THROW(bicop_.pdf_deriv(u, "par1", P.topRows(n - 1)));
}

// Bicop scores/gradient/Hessian are thin aggregations of the log-density
// parameter derivatives. Verify the definitional identities (scores columns
// are logpdf_deriv, gradient is their mean, hessian averages hessian_full),
// the covariance/bundled-result helpers, and independent finite-difference
// checks of the averaged gradient and Hessian.
TEST_P(ParBicopTest, scores_gradient_hessian_match_derivatives)
{
  if (!needs_check_)
    return;

  auto family = bicop_.get_family();
  auto rotation = bicop_.get_rotation();

  // deterministic interior grid (derivatives explode at the boundary)
  const Eigen::Index m = 9;
  Eigen::MatrixXd u(m * m, 2);
  for (Eigen::Index i = 0; i < m; ++i) {
    for (Eigen::Index j = 0; j < m; ++j) {
      u(i * m + j, 0) = 0.05 + 0.1 * static_cast<double>(i);
      u(i * m + j, 1) = 0.05 + 0.1 * static_cast<double>(j);
    }
  }
  const Eigen::Index n = u.rows();
  const Eigen::Index p = bicop_.get_parameters().size();

  // parameters strictly inside the bounds for stable finite differences
  Eigen::VectorXd par(p), lb(p), ub(p);
  if (p > 0) {
    par = bicop_.get_parameters();
    lb = bicop_.get_parameters_lower_bounds();
    ub = bicop_.get_parameters_upper_bounds();
    for (Eigen::Index k = 0; k < p; ++k) {
      par(k) = std::min(std::max(par(k), lb(k) + 1e-2), ub(k) - 1e-2);
    }
  }
  Bicop cop(family, rotation, par);

  Eigen::MatrixXd s = cop.scores(u);
  ASSERT_EQ(s.rows(), n);
  ASSERT_EQ(s.cols(), p);

  // scores columns are the log-density parameter derivatives
  for (Eigen::Index k = 0; k < p; ++k) {
    ASSERT_TRUE(
      all_close(s.col(k), cop.logpdf_deriv(u, "par" + std::to_string(k + 1))))
      << cop.str();
  }

  // gradient = observation-average of the scores; scores_full carries the same
  // matrix; scores_cov is the mean-centered covariance
  ASSERT_TRUE(all_close(
    cop.gradient(u), s.colwise().mean().transpose().eval(), 1e-12, 1e-12))
    << cop.str();
  ASSERT_TRUE(all_close(cop.scores_full(u).scores, s)) << cop.str();
  Eigen::MatrixXd sc = s.rowwise() - s.colwise().mean();
  ASSERT_TRUE(
    all_close(cop.scores_cov(u), (sc.adjoint() * sc) / static_cast<double>(n)))
    << cop.str();

  // hessian: symmetric, equals the mean of the per-observation Hessians
  Eigen::MatrixXd H = cop.hessian(u);
  ASSERT_EQ(H.rows(), p);
  ASSERT_EQ(H.cols(), p);
  ASSERT_TRUE(all_close(H, H.transpose().eval())) << cop.str();

  auto hess_full = cop.hessian_full(u);
  ASSERT_EQ(static_cast<Eigen::Index>(hess_full.size()), n);
  Eigen::MatrixXd H_avg = Eigen::MatrixXd::Zero(p, p);
  for (Eigen::Index i = 0; i < n; ++i) {
    ASSERT_TRUE(all_close(hess_full[i], hess_full[i].transpose().eval()))
      << cop.str();
    H_avg += hess_full[i];
  }
  if (n > 0)
    H_avg /= static_cast<double>(n);
  ASSERT_TRUE(all_close(H, H_avg, 1e-12, 1e-12)) << cop.str();

  if (p > 0) {
    // gradient against a finite difference of the mean log-density
    for (Eigen::Index k = 0; k < p; ++k) {
      double h = 1e-4 * std::max(1.0, std::abs(par(k)));
      Eigen::VectorXd par_p = par, par_m = par;
      par_p(k) += h;
      par_m(k) -= h;
      Bicop cop_p(family, rotation, par_p), cop_m(family, rotation, par_m);
      double fd = (cop_p.pdf(u).array().log().mean() -
                   cop_m.pdf(u).array().log().mean()) /
                  (2 * h);
      ASSERT_NEAR(cop.gradient(u)(k), fd, 1e-3 * (1.0 + std::abs(fd)))
        << cop.str();
    }

    // hessian against a finite difference of the averaged scores
    for (Eigen::Index a = 0; a < p; ++a) {
      for (Eigen::Index b = 0; b < p; ++b) {
        double h = 1e-4 * std::max(1.0, std::abs(par(b)));
        Eigen::VectorXd par_p = par, par_m = par;
        par_p(b) += h;
        par_m(b) -= h;
        Bicop cop_p(family, rotation, par_p), cop_m(family, rotation, par_m);
        double fd =
          (cop_p.scores(u).col(a).mean() - cop_m.scores(u).col(a).mean()) /
          (2 * h);
        ASSERT_NEAR(H(a, b), fd, 5e-3 * (1.0 + std::abs(fd))) << cop.str();
      }
    }
  }
}

// Per-row-parameter scores/gradient/Hessian must match a loop over
// single-parameter Bicops, be thread-count-invariant, and reduce to the
// stored-parameter path when a single parameter set is broadcast.
TEST_P(ParBicopTest, scores_per_row_parameters_match_loop)
{
  if (!needs_check_)
    return;
  if (bicop_.get_parameters().size() == 0)
    return;

  auto family = bicop_.get_family();
  auto rotation = bicop_.get_rotation();
  auto var_types = bicop_.get_var_types();
  Eigen::Index n = 100;
  Eigen::MatrixXd u =
    bicop_.simulate(static_cast<size_t>(n), false, { 1, 2, 3, 4, 5 });

  Eigen::VectorXd lb = bicop_.get_parameters_lower_bounds();
  Eigen::VectorXd ub = bicop_.get_parameters_upper_bounds();
  Eigen::Index p = lb.size();
  Eigen::VectorXd a = lb + 0.2 * (ub - lb);
  Eigen::VectorXd c = lb + 0.6 * (ub - lb);
  Eigen::MatrixXd P(n, p);
  for (Eigen::Index i = 0; i < n; ++i) {
    double w = static_cast<double>(i % 5) / 4.0;
    P.row(i) = ((1 - w) * a + w * c).transpose();
  }

  // scores(u, P): row i is the score at (u_i, P_i)
  Eigen::MatrixXd s = bicop_.scores(u, P);
  ASSERT_EQ(s.rows(), n);
  ASSERT_EQ(s.cols(), p);
  for (Eigen::Index k = 0; k < p; ++k) {
    ASSERT_TRUE(all_close(
      s.col(k), bicop_.logpdf_deriv(u, "par" + std::to_string(k + 1), P)))
      << bicop_.str();
  }

  // ground truth: loop over single-parameter Bicops
  Eigen::MatrixXd Href = Eigen::MatrixXd::Zero(p, p);
  auto hess_full = bicop_.hessian_full(u, P);
  ASSERT_EQ(static_cast<Eigen::Index>(hess_full.size()), n);
  for (Eigen::Index i = 0; i < n; ++i) {
    Bicop bi(family, rotation, P.row(i).transpose().eval(), var_types);
    Eigen::MatrixXd ui = u.row(i);
    ASSERT_TRUE(all_close(s.row(i), bi.scores(ui).row(0), 1e-8, 1e-8))
      << bicop_.str();
    ASSERT_TRUE(all_close(hess_full[i], bi.hessian(ui), 1e-8, 1e-8))
      << bicop_.str();
    Href += hess_full[i];
  }
  Href /= static_cast<double>(n);
  ASSERT_TRUE(all_close(bicop_.hessian(u, P), Href, 1e-10, 1e-10))
    << bicop_.str();

  // threading parity
  ASSERT_TRUE(
    all_close(bicop_.scores(u, P, 3), bicop_.scores(u, P, 1), 1e-12, 1e-12))
    << bicop_.str();

  // broadcasting the stored parameters matches the single-argument path
  Eigen::MatrixXd Pb = bicop_.get_parameters().transpose().replicate(n, 1);
  ASSERT_TRUE(all_close(bicop_.scores(u, Pb), bicop_.scores(u), 1e-10, 1e-10))
    << bicop_.str();
  ASSERT_TRUE(
    all_close(bicop_.gradient(u, Pb), bicop_.gradient(u), 1e-10, 1e-10))
    << bicop_.str();
  ASSERT_TRUE(all_close(bicop_.hessian(u, Pb), bicop_.hessian(u), 1e-10, 1e-10))
    << bicop_.str();

  // validation errors propagate through format_parameters
  EXPECT_ANY_THROW(bicop_.scores(u, P.topRows(n - 1)));
}

// scores/gradient/Hessian require parametric families and continuous
// variables, mirroring the derivative preconditions.
TEST(BicopScores, reject_discrete_and_nonparametric)
{
  Eigen::MatrixXd u(3, 2);
  u << 0.2, 0.3, 0.5, 0.6, 0.7, 0.4;

  Bicop tll(BicopFamily::tll);
  EXPECT_ANY_THROW(tll.scores(u));
  EXPECT_ANY_THROW(tll.hessian(u));

  Bicop cl(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2.0));
  cl.set_var_types({ "d", "d" });
  Eigen::MatrixXd u4(3, 4);
  u4.leftCols(2) = u;
  u4.rightCols(2) = (u.array() * 0.9).matrix();
  EXPECT_ANY_THROW(cl.scores(u4));
  EXPECT_ANY_THROW(cl.hessian_full(u4));
}

// The per-row loglik overload takes num_threads by default (it was the only
// per-row method lacking the default); calling it without the argument must
// compile and equal the explicit single-threaded call.
TEST(BicopPerRowParameters, loglik_default_num_threads)
{
  Bicop cop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2.0));
  Eigen::MatrixXd u = cop.simulate(20, false, { 1 });
  Eigen::MatrixXd P = cop.get_parameters().transpose().replicate(u.rows(), 1);
  EXPECT_NEAR(cop.loglik(u, P), cop.loglik(u, P, 1), 1e-12);
}

// Derivatives must match the VineCopula R implementation (BiCopDeriv,
// BiCopDeriv2, BiCopHfuncDeriv, BiCopHfuncDeriv2). VineCopula encodes
// rotations in the family code with negated parameters, so parameter
// derivatives flip sign once per parameter differentiation at 90/270
// (chain rule for theta -> -theta); argument derivatives need no fix.
// VineCopula's BiCopHfuncDeriv* differentiate h2(u1|u2); oracles for h1
// come from swapped arguments with the 90/270 code decades exchanged.
TEST_P(ParBicopTest, parametric_bicop_derivatives_match_R)
{
  if (!needs_check_)
    return;
  // the R oracle only implements derivatives for these families (indep is
  // trivial and covered by the finite-difference/identity tests)
  std::vector<BicopFamily> supported = {
    BicopFamily::gaussian, BicopFamily::student, BicopFamily::clayton,
    BicopFamily::gumbel,   BicopFamily::frank,   BicopFamily::joe
  };
  if (!is_member(bicop_.get_family(), supported))
    return;
  SKIP_WITHOUT_RSCRIPT();

  int n = 500;
  test_r_parity::RTempDir dir;
  dir.run(TEST_BICOP_DERIV,
          std::to_string(n) + " " + std::to_string(get_family()) + " " +
            std::to_string(get_par()) + " " + std::to_string(get_par2()));
  Eigen::MatrixXd results =
    tools_eigen::read_matxd(dir.file("temp_deriv").c_str());

  Eigen::MatrixXd u = results.block(0, 0, n, 2);
  bool st = (bicop_.get_family() == BicopFamily::student);
  bool r90 = is_member(bicop_.get_rotation(), { 90, 270 });
  double s = r90 ? -1.0 : 1.0;
  auto col = [&](int k) { return results.block(0, k - 1, n, 1).eval(); };
  auto check = [&](const Eigen::VectorXd& val,
                   int k,
                   double sign,
                   const std::string& what) {
    ASSERT_TRUE(all_close(val, (sign * col(k)).eval(), 1e-4, 1e-4))
      << bicop_.str() << what << " (oracle column " << k << ")";
  };

  // first derivatives of the density
  check(bicop_.pdf_deriv(u, "par1"), 3, s, "pdf_deriv par1");
  if (st)
    check(bicop_.pdf_deriv(u, "par2"), 4, s, "pdf_deriv par2");
  check(bicop_.pdf_deriv(u, "u1"), 5, 1.0, "pdf_deriv u1");
  check(bicop_.pdf_deriv(u, "u2"), 6, 1.0, "pdf_deriv u2");

  // first derivatives of the log-density
  check(bicop_.logpdf_deriv(u, "par1"), 7, s, "logpdf_deriv par1");
  if (st)
    check(bicop_.logpdf_deriv(u, "par2"), 8, s, "logpdf_deriv par2");

  // second derivatives of the density (the pure second parameter derivatives
  // at 90/270 were fixed in VineCopula 2.6.2, tnagler/VineCopula #102)
  check(bicop_.pdf_deriv2(u, "par1par1"), 9, 1.0, "pdf_deriv2 par1par1");
  if (st)
    check(bicop_.pdf_deriv2(u, "par2par2"), 10, 1.0, "pdf_deriv2 par2par2");
  check(bicop_.pdf_deriv2(u, "u1u1"), 11, 1.0, "pdf_deriv2 u1u1");
  check(bicop_.pdf_deriv2(u, "u2u2"), 12, 1.0, "pdf_deriv2 u2u2");
  if (st)
    check(bicop_.pdf_deriv2(u, "par1par2"), 13, 1.0, "pdf_deriv2 par1par2");
  check(bicop_.pdf_deriv2(u, "par1u1"), 14, s, "pdf_deriv2 par1u1");
  if (st)
    check(bicop_.pdf_deriv2(u, "par2u1"), 15, s, "pdf_deriv2 par2u1");
  check(bicop_.pdf_deriv2(u, "par1u2"), 16, s, "pdf_deriv2 par1u2");
  if (st)
    check(bicop_.pdf_deriv2(u, "par2u2"), 17, s, "pdf_deriv2 par2u2");

  // derivatives of the second h-function h2(u1|u2)
  check(bicop_.hfunc2_deriv(u, "par1"), 18, s, "hfunc2_deriv par1");
  if (st)
    check(bicop_.hfunc2_deriv(u, "par2"), 19, s, "hfunc2_deriv par2");
  check(bicop_.hfunc2_deriv(u, "u2"), 20, 1.0, "hfunc2_deriv u2");
  check(bicop_.hfunc2_deriv2(u, "par1par1"), 21, 1.0, "hfunc2_deriv2 par1par1");
  if (st)
    check(
      bicop_.hfunc2_deriv2(u, "par2par2"), 22, 1.0, "hfunc2_deriv2 par2par2");
  check(bicop_.hfunc2_deriv2(u, "u2u2"), 23, 1.0, "hfunc2_deriv2 u2u2");
  if (st)
    check(
      bicop_.hfunc2_deriv2(u, "par1par2"), 24, 1.0, "hfunc2_deriv2 par1par2");
  check(bicop_.hfunc2_deriv2(u, "par1u2"), 25, s, "hfunc2_deriv2 par1u2");
  if (st)
    check(bicop_.hfunc2_deriv2(u, "par2u2"), 26, s, "hfunc2_deriv2 par2u2");

  // derivatives of the first h-function h1(u2|u1); the swapped oracle's
  // "u2" selector corresponds to our u1 (the conditioning argument)
  check(bicop_.hfunc1_deriv(u, "par1"), 27, s, "hfunc1_deriv par1");
  if (st)
    check(bicop_.hfunc1_deriv(u, "par2"), 28, s, "hfunc1_deriv par2");
  check(bicop_.hfunc1_deriv(u, "u1"), 29, 1.0, "hfunc1_deriv u1");
  check(bicop_.hfunc1_deriv2(u, "par1par1"), 30, 1.0, "hfunc1_deriv2 par1par1");
  if (st)
    check(
      bicop_.hfunc1_deriv2(u, "par2par2"), 31, 1.0, "hfunc1_deriv2 par2par2");
  check(bicop_.hfunc1_deriv2(u, "u1u1"), 32, 1.0, "hfunc1_deriv2 u1u1");
  if (st)
    check(
      bicop_.hfunc1_deriv2(u, "par1par2"), 33, 1.0, "hfunc1_deriv2 par1par2");
  check(bicop_.hfunc1_deriv2(u, "par1u1"), 34, s, "hfunc1_deriv2 par1u1");
  if (st)
    check(bicop_.hfunc1_deriv2(u, "par2u1"), 35, s, "hfunc1_deriv2 par2u1");
}

// Selector and family validation for the derivative methods
TEST(BicopDerivatives, selector_and_family_validation)
{
  Eigen::MatrixXd u(2, 2);
  u << 0.3, 0.4, 0.5, 0.6;

  // nonparametric families have no derivatives
  Bicop tll(BicopFamily::tll);
  EXPECT_ANY_THROW(tll.pdf_deriv(u, "u1"));
  EXPECT_ANY_THROW(tll.pdf_deriv2(u, "u1u1"));
  EXPECT_ANY_THROW(tll.hfunc1_deriv(u, "u1"));
  EXPECT_ANY_THROW(tll.hfunc2_deriv(u, "u2"));
  EXPECT_ANY_THROW(tll.logpdf_deriv(u, "u1"));

  Bicop cl(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2.0));

  // discrete variable types are rejected
  Bicop cl_disc = cl;
  cl_disc.set_var_types({ "d", "c" });
  Eigen::MatrixXd u4(2, 4);
  u4 << 0.3, 0.4, 0.2, 0.4, 0.5, 0.6, 0.4, 0.6;
  EXPECT_ANY_THROW(cl_disc.pdf_deriv(u4, "u1"));
  EXPECT_ANY_THROW(cl_disc.hfunc1_deriv(u4, "par1"));

  // selectors referring to nonexistent parameters (or nonsense) are rejected
  EXPECT_ANY_THROW(cl.pdf_deriv(u, "par2"));
  EXPECT_ANY_THROW(cl.pdf_deriv(u, "bogus"));
  EXPECT_ANY_THROW(cl.pdf_deriv(u, ""));
  EXPECT_ANY_THROW(cl.pdf_deriv(u, "par1u1"));    // second order selector
  EXPECT_ANY_THROW(cl.pdf_deriv2(u, "par1u1u2")); // third order selector
  Bicop ind(BicopFamily::indep);
  EXPECT_ANY_THROW(ind.pdf_deriv(u, "par1")); // no parameters

  // aliases: "par" = "par1", components may come in any order
  EXPECT_TRUE(
    all_close(cl.pdf_deriv(u, "par"), cl.pdf_deriv(u, "par1"), 0.0, 0.0));
  EXPECT_TRUE(
    all_close(cl.pdf_deriv2(u, "par"), cl.pdf_deriv2(u, "par1par1"), 0.0, 0.0));
  EXPECT_TRUE(all_close(
    cl.pdf_deriv2(u, "u1par1"), cl.pdf_deriv2(u, "par1u1"), 0.0, 0.0));

  // independence copula: argument derivatives vanish, h-function derivative
  // w.r.t. the conditioned argument is the density (= 1)
  EXPECT_TRUE(
    all_close(ind.pdf_deriv(u, "u1"), Eigen::VectorXd::Zero(2), 1e-10, 1e-10));
  EXPECT_TRUE(all_close(
    ind.hfunc1_deriv(u, "u1"), Eigen::VectorXd::Zero(2), 1e-10, 1e-10));
  EXPECT_TRUE(all_close(
    ind.hfunc1_deriv(u, "u2"), Eigen::VectorXd::Ones(2), 1e-10, 1e-10));
}

// Boundary-parameter smoke check: derivatives stay finite at the parameter
// bounds where the closed forms have removable singularities (BB8 delta = 1,
// Tawn psi_i = 0, BB1 theta = 0). The finite-difference test cannot see this
// (it keeps parameters off the bounds).
TEST(BicopDerivatives, boundary_params_finite)
{
  Eigen::MatrixXd u(4, 2);
  u << 0.2, 0.7, 0.4, 0.4, 0.6, 0.3, 0.8, 0.9;

  auto finite_at_boundary = [&u](const Bicop& c) {
    for (const std::string& d : { std::string("par1"), std::string("u1") }) {
      EXPECT_TRUE(c.pdf_deriv(u, d).allFinite())
        << c.get_family_name() << " " << d;
      EXPECT_TRUE(c.hfunc1_deriv(u, d).allFinite())
        << c.get_family_name() << " " << d;
    }
    EXPECT_TRUE(c.pdf_deriv2(u, "par1par1").allFinite()) << c.get_family_name();
    EXPECT_TRUE(c.hfunc2_deriv(u, "par1").allFinite()) << c.get_family_name();
    EXPECT_TRUE(c.logpdf_deriv(u, "par1").allFinite()) << c.get_family_name();
  };

  Eigen::VectorXd bb8(2);
  bb8 << 2.0, 1.0; // delta at its upper bound (BB8 degenerates to Joe)
  finite_at_boundary(Bicop(BicopFamily::bb8, 0, bb8));

  Eigen::VectorXd tawn(3);
  tawn << 0.0, 0.5, 3.0; // psi1 at its lower bound
  finite_at_boundary(Bicop(BicopFamily::tawn, 0, tawn));
  tawn << 0.5, 0.0, 3.0; // psi2 at its lower bound
  finite_at_boundary(Bicop(BicopFamily::tawn, 0, tawn));

  Eigen::VectorXd bb1(2);
  bb1 << 0.0, 1.5; // theta at its lower bound
  finite_at_boundary(Bicop(BicopFamily::bb1, 0, bb1));
}

// Densities and scores against 50-digit references (generic Archimedean
// formula in mpmath) where cancellation, overflow or a removable singularity
// make a direct evaluation inaccurate or NaN.
TEST(BicopNumerics, densities_and_scores_near_bounds)
{
  Eigen::MatrixXd u(1, 2);
  auto par = [](std::initializer_list<double> values) {
    Eigen::VectorXd p(values.size());
    Eigen::Index i = 0;
    for (double v : values)
      p(i++) = v;
    return p;
  };
  auto rel = [](double x, double ref) { return std::fabs(x / ref - 1); };

  u << 1 - 1e-6, 1 - 1e-6;
  EXPECT_LT(
    rel(Bicop(BicopFamily::joe, 0, par({ 30 })).pdf(u)(0), 7419460.7169766181),
    1e-9);
  EXPECT_LT(rel(Bicop(BicopFamily::gumbel, 0, par({ 40 })).pdf(u)(0),
                9920432.0436291288),
            1e-9);

  u << 0.9998, 0.9997;
  EXPECT_LT(rel(Bicop(BicopFamily::bb7, 0, par({ 4.37, 2.29 })).pdf(u)(0),
                2169.2232222943863),
            1e-9);

  u << 0.994, 0.992;
  Bicop bb8(BicopFamily::bb8, 0, par({ 8, 0.99956 }));
  EXPECT_LT(rel(bb8.logpdf_deriv(u, "par1")(0), -0.077023809888523815), 1e-8);
  EXPECT_LT(rel(bb8.logpdf_deriv(u, "par2")(0), -82.265272333492775), 1e-8);

  // removable singularities: BB1 is Gumbel at theta = 0, Frank and Tawn are
  // the independence copula at theta = 0 and psi1 = psi2 = 0
  u << 0.3, 0.6;
  EXPECT_LT(rel(Bicop(BicopFamily::bb1, 0, par({ 0, 2 })).pdf(u)(0),
                0.95312149796093531),
            1e-9);
  EXPECT_NEAR(Bicop(BicopFamily::frank, 0, par({ 0 })).pdf(u)(0), 1.0, 1e-5);
  EXPECT_NEAR(
    Bicop(BicopFamily::tawn, 0, par({ 0, 0, 3 })).pdf(u)(0), 1.0, 1e-8);
}

// Maximum-likelihood fits reach the maxima of a derivative-free reference
// search over the whole parameter box (`mle_study`), including the cases of
// issue #810, whose maxima are far from the values matching Kendall's tau.
TEST(BicopMle, reaches_reference_maxima)
{
  auto fit = [](const Eigen::MatrixXd& u, BicopFamily family, int rotation) {
    Bicop bc(family, rotation);
    bc.fit(u, FitControlsBicop({ family }, "mle"));
    return bc;
  };
  auto sample = [](BicopFamily family, const Eigen::VectorXd& par, size_t n) {
    return Bicop(family, 0, par).simulate(n, false, { 1 });
  };

  Eigen::MatrixXd u =
    sample(BicopFamily::frank, Eigen::VectorXd::Constant(1, 8), 2000);
  Bicop clayton = fit(u, BicopFamily::clayton, 180);
  EXPECT_NEAR(clayton.get_parameters()(0), 1.51834, 1e-4);
  EXPECT_GT(clayton.get_loglik(), 620.608);
  Bicop joe = fit(u, BicopFamily::joe, 0);
  EXPECT_NEAR(joe.get_parameters()(0), 2.39946, 1e-4);
  EXPECT_GT(joe.get_loglik(), 599.919);

  // the optimum is on a bound in one of two dimensions
  Eigen::VectorXd student(2);
  student << 0.97, 4.0;
  u = sample(BicopFamily::student, student, 2000);
  Bicop bb8 = fit(u, BicopFamily::bb8, 0);
  EXPECT_EQ(bb8.get_parameters()(0), 8.0);
  EXPECT_NEAR(bb8.get_parameters()(1), 0.966904, 1e-5);
  EXPECT_GT(bb8.get_loglik(), 2347.610);

  // two local maxima, at theta = 1 (1521.5) and at theta = 6 (the global one)
  u = sample(BicopFamily::gaussian,
             Eigen::VectorXd::Constant(
               1, std::sin(0.45 * boost::math::constants::pi<double>())),
             1000);
  Bicop bb7 = fit(u, BicopFamily::bb7, 0);
  EXPECT_EQ(bb7.get_parameters()(0), 6.0);
  EXPECT_NEAR(bb7.get_parameters()(1), 9.1719, 1e-3);
  EXPECT_GT(bb7.get_loglik(), 1636.837);

  // a large theta
  Eigen::VectorXd tawn(3);
  tawn << 0.9, 0.6, 12.0;
  u = sample(BicopFamily::tawn, tawn, 1000);
  Bicop tawn_fit = fit(u, BicopFamily::tawn, 0);
  EXPECT_GT(tawn_fit.get_parameters()(2), 7.0);
  EXPECT_GE(tawn_fit.get_loglik(), Bicop(BicopFamily::tawn, 0, tawn).loglik(u));

  // strongly asymmetric with a small Kendall's tau (0.09), where equal
  // asymmetry weights fit worse than independence
  tawn << 0.15, 1.0, 10.0;
  u = Bicop(BicopFamily::tawn, 0, tawn).simulate(500, false, { 3 });
  tawn_fit = fit(u, BicopFamily::tawn, 0);
  EXPECT_GE(tawn_fit.get_loglik(), Bicop(BicopFamily::tawn, 0, tawn).loglik(u));
}

// A BB family fits at least as well as a one-parameter family it contains when
// that family's fit lies within its bounds, also where the likelihood has
// another local maximum away from the nested family.
TEST(BicopMle, fits_at_least_as_well_as_nested_families)
{
  struct Nested
  {
    BicopFamily family;
    BicopFamily sub;
    Eigen::Index index; // the coordinate holding the nested parameter
  };
  const std::vector<Nested> nested = {
    { BicopFamily::bb1, BicopFamily::clayton, 0 },
    { BicopFamily::bb1, BicopFamily::gumbel, 1 },
    { BicopFamily::bb6, BicopFamily::gumbel, 1 },
    { BicopFamily::bb6, BicopFamily::joe, 0 },
    { BicopFamily::bb7, BicopFamily::clayton, 1 },
    { BicopFamily::bb8, BicopFamily::joe, 0 }
  };
  auto check = [&](const Eigen::MatrixXd& u,
                   const Eigen::VectorXd& w,
                   const std::vector<std::string>& var_types = { "c", "c" }) {
    for (int rotation : { 0, 180 }) {
      for (const auto& n : nested) {
        FitControlsBicop controls;
        controls.set_weights(w);
        Bicop family(n.family, rotation), sub(n.sub, rotation);
        family.set_var_types(var_types);
        sub.set_var_types(var_types);
        family.fit(u, controls);
        sub.fit(u, controls);
        const double par = sub.get_parameters()(0);
        if (par < family.get_parameters_lower_bounds()(n.index) ||
            par > family.get_parameters_upper_bounds()(n.index)) {
          continue;
        }
        EXPECT_GE(family.get_loglik(),
                  sub.get_loglik() - 1e-6 * (1 + std::fabs(sub.get_loglik())))
          << family.str() << " vs " << sub.str();
      }
    }
  };
  auto gumbel = [](double theta, size_t n, int seed) {
    return Bicop(BicopFamily::gumbel, 0, Eigen::VectorXd::Constant(1, theta))
      .simulate(n, false, { seed });
  };

  // the best BB7 fit at rotation 180 is on the Clayton edge
  check(gumbel(10, 200, 1), Eigen::VectorXd());
  // the best BB8 fit at rotation 0 is on the Joe edge, with exponential weights
  Eigen::VectorXd w(500);
  for (Eigen::Index i = 0; i < w.size(); ++i) {
    w(i) = std::pow(0.5, static_cast<double>(w.size() - 1 - i) / 126);
  }
  check(gumbel(5, 500, 3), w);
  // the best BB7 fit at rotation 0 is on the Clayton edge, with a binary first
  // variable; the likelihood has another maximum at theta = 6
  Eigen::MatrixXd v =
    Bicop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 18))
      .simulate(300, false, { 1 });
  Eigen::MatrixXd x(v.rows(), 4);
  x << (v.col(0).array() * 2).ceil() / 2, v.col(1),
    (v.col(0).array() * 2).floor() / 2, v.col(1);
  check(x, Eigen::VectorXd(), { "d", "c" });

  // #810: the maximum of BB7 at rotation 180 is next to the Clayton edge, at
  // theta = 1.006 (3352.33), and above the Clayton fit (3351.86)
  Eigen::MatrixXd u = gumbel(9, 2000, 2);
  Bicop bb7(BicopFamily::bb7, 180);
  bb7.fit(u, FitControlsBicop());
  EXPECT_NEAR(bb7.get_parameters()(0), 1.0056, 1e-3);
  EXPECT_GT(bb7.get_loglik(), 3352.32);
}

// Identical columns: densities are extreme and most maxima lie at the upper
// bounds; fits are finite and at least as good as at an interior point.
TEST(BicopMle, identical_columns)
{
  Eigen::MatrixXd u = tools_stats::simulate_uniform(200, 2, false, { 1 });
  u.col(1) = u.col(0);
  for (auto family : bicop_families::parametric) {
    if (family == BicopFamily::indep) {
      continue;
    }
    Bicop bc(family);
    const Eigen::VectorXd lb = bc.get_parameters_lower_bounds();
    const Eigen::VectorXd ub = bc.get_parameters_upper_bounds();
    bc.fit(u);
    EXPECT_TRUE(std::isfinite(bc.get_loglik())) << bc.str();
    Bicop inside(family, 0, (lb + 9 * ub) / 10);
    EXPECT_GE(bc.get_loglik(), inside.loglik(u)) << bc.str();
  }
}

// Kendall's tau is undefined for a constant column or zero weights: fits are
// finite nevertheless.
TEST(BicopMle, undefined_kendalls_tau)
{
  Eigen::MatrixXd u = tools_stats::simulate_uniform(50, 2, false, { 1 });
  Eigen::MatrixXd constant = u;
  constant.col(0).setConstant(0.3);
  FitControlsBicop zero_weights;
  zero_weights.set_weights(Eigen::VectorXd::Zero(u.rows()));
  for (auto family : bicop_families::parametric) {
    Bicop bc(family);
    bc.fit(constant);
    EXPECT_TRUE(bc.get_parameters().allFinite()) << bc.str();
    EXPECT_GE(bc.get_loglik(), -1e-6) << bc.str();
    bc.fit(u, zero_weights);
    EXPECT_TRUE(bc.get_parameters().allFinite()) << bc.str();
    EXPECT_EQ(bc.get_loglik(), 0.0) << bc.str();
  }
}

// Student's correlation inverts the sample's Kendall's tau, however strong or
// weak the dependence, and the fit is then close to maximum likelihood.
TEST(BicopItau, student_inverts_kendalls_tau)
{
  FitControlsBicop itau({ BicopFamily::student }, "itau");
  Eigen::MatrixXd u;
  for (double rho : { 0.0, 0.5, -0.999, 0.999 }) {
    Eigen::VectorXd par(2);
    par << rho, 4.0;
    u = Bicop(BicopFamily::student, 0, par).simulate(500, false, { 2 });
    const double tau = wdm::wdm(u, "tau")(0, 1);
    if (rho == 0.0) {
      ASSERT_LT(std::fabs(tau), 0.01);
    }
    Bicop fit(BicopFamily::student), best(BicopFamily::student);
    fit.fit(u, itau);
    best.fit(u);
    EXPECT_NEAR(
      fit.get_parameters()(0), std::sin(constant::pi * tau / 2), 1e-14);
    EXPECT_NEAR(fit.get_loglik(), best.get_loglik(), 1.0) << fit.str();
  }

  // strong dependence with the first variable in 50 levels, and with weights
  Eigen::MatrixXd x(u.rows(), 4);
  x << (u.col(0).array() * 50).ceil() / 50, u.col(1),
    (u.col(0).array() * 50).floor() / 50, u.col(1);
  Bicop discrete(BicopFamily::student);
  discrete.set_var_types({ "d", "c" });
  discrete.fit(x, itau);
  double tau = wdm::wdm(x.leftCols(2), "tau")(0, 1);
  EXPECT_NEAR(
    discrete.get_parameters()(0), std::sin(constant::pi * tau / 2), 1e-14);

  const Eigen::VectorXd w = tools_stats::simulate_uniform(500, 1, false, { 2 });
  itau.set_weights(w);
  Bicop weighted(BicopFamily::student);
  weighted.fit(u, itau);
  tau = wdm::wdm(u, "tau", w)(0, 1);
  EXPECT_NEAR(
    weighted.get_parameters()(0), std::sin(constant::pi * tau / 2), 1e-14);
}

// Kendall's tau can be undefined, or +/- 1, where the elliptical densities
// degenerate: fits stay usable.
TEST(BicopItau, fits_without_an_interior_kendalls_tau)
{
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(50, 2, false, { 1 });
  Eigen::MatrixXd identical = u, reversed = u, constant = u;
  identical.col(1) = u.col(0);
  reversed.col(1) = 1 - u.col(0).array();
  constant.col(0).setConstant(0.3);
  auto check_fits = [](const Eigen::MatrixXd& x, FitControlsBicop controls) {
    for (auto family : bicop_families::itau) {
      if (family == BicopFamily::indep) {
        continue;
      }
      controls.set_family_set({ family });
      Bicop fit(family);
      fit.fit(x, controls);
      EXPECT_TRUE(fit.get_parameters().allFinite()) << fit.str();
      EXPECT_TRUE(fit.pdf(x).allFinite()) << fit.str();
      EXPECT_TRUE(std::isfinite(fit.get_loglik())) << fit.str();
    }
  };
  FitControlsBicop controls(bicop_families::itau, "itau");
  for (const auto& x :
       { identical, reversed, constant, Eigen::MatrixXd(u.topRows(1)) }) {
    check_fits(x, controls);
  }
  controls.set_weights(Eigen::VectorXd::Unit(u.rows(), 3));
  check_fits(u, controls);

  for (auto family : bicop_families::elliptical) {
    FitControlsBicop select({ BicopFamily::indep, family }, "itau");
    for (const auto& x : { identical, reversed }) {
      EXPECT_EQ(Bicop(x, select).get_family(), family);
    }
  }

  // a tau below 1 can still round the correlation to 1
  Eigen::MatrixXd swapped(30000, 2);
  swapped.col(0) = Eigen::VectorXd::LinSpaced(30000, 1, 30000) / 30001;
  swapped.col(1) = swapped.col(0);
  std::swap(swapped(0, 1), swapped(1, 1));
  ASSERT_LT(wdm::wdm(swapped, "tau")(0, 1), 1);
  check_fits(swapped, FitControlsBicop(bicop_families::itau, "itau"));
}

// Discrete and weighted fits are no worse than the true parameters.
TEST(BicopMle, discrete_and_weighted_fits)
{
  Eigen::VectorXd bb8(2), tawn(3);
  bb8 << 3.0, 0.8;
  tawn << 0.8, 0.5, 2.0;
  std::vector<Bicop> models = {
    Bicop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.7)),
    Bicop(BicopFamily::clayton, 0, Eigen::VectorXd::Constant(1, 2.0)),
    Bicop(BicopFamily::bb8, 0, bb8),
    Bicop(BicopFamily::tawn, 0, tawn)
  };
  const std::vector<std::vector<std::string>> var_types = { { "d", "c" },
                                                            { "d", "d" } };
  for (auto truth : models) {
    const auto family = truth.get_family();
    Eigen::MatrixXd u = truth.simulate(500, false, { 3 });
    for (const auto& types : var_types) {
      Eigen::MatrixXd x(u.rows(), 4);
      x.leftCols(2) = (u.array() * 10).ceil() / 10;
      x.rightCols(2) = (u.array() * 10).floor() / 10;
      if (types[1] == "c") {
        x.col(1) = u.col(1);
        x.col(3) = u.col(1);
      }
      Bicop fitted(family);
      fitted.set_var_types(types);
      fitted.fit(x, FitControlsBicop({ family }, "mle"));
      truth.set_var_types(types);
      EXPECT_GE(fitted.get_loglik(), truth.loglik(x) - 1e-8)
        << fitted.str() << " " << types[1];
    }
    truth.set_var_types({ "c", "c" });

    Eigen::VectorXd w =
      (1.0 + 0.5 * Eigen::ArrayXd::LinSpaced(u.rows(), -1.0, 1.0).sin())
        .matrix();
    FitControlsBicop controls({ family }, "mle");
    controls.set_weights(w);
    Bicop fitted(family);
    fitted.fit(u, controls);
    double truth_ll = (truth.pdf(u).array().log() * w.array()).sum();
    EXPECT_GE(fitted.get_loglik(), truth_ll - 1e-8) << fitted.str();
  }
}

// Test that nonparametric families reject per-row parameters
TEST(BicopPerRowParameters, tll_throws)
{
  Bicop tll(BicopFamily::tll);
  Eigen::MatrixXd u(2, 2);
  u << 0.3, 0.4, 0.5, 0.6;
  Eigen::MatrixXd parameters(2, 1);
  parameters << 1.0, 1.0;
  EXPECT_ANY_THROW(tll.pdf(u, parameters));
}

// The independence copula has no parameters (p = 0); the per-row overloads
// accept an n x 0 matrix and fall back to the parameter-free leaves.
TEST(BicopPerRowParameters, independence_zero_parameters)
{
  Bicop ind(BicopFamily::indep);
  const Eigen::Index n = 20;
  Eigen::MatrixXd u = ind.simulate(static_cast<size_t>(n), false, { 1, 2, 3 });
  Eigen::MatrixXd P(n, 0); // no parameters
  EXPECT_TRUE(all_close(ind.pdf(u, P), ind.pdf(u)));
  EXPECT_TRUE(all_close(ind.cdf(u, P), ind.cdf(u)));
  EXPECT_TRUE(all_close(ind.hfunc1(u, P), ind.hfunc1(u)));
  EXPECT_TRUE(all_close(ind.hfunc2(u, P), ind.hfunc2(u)));
  EXPECT_TRUE(all_close(ind.hinv1(u, P), ind.hinv1(u)));
  EXPECT_TRUE(all_close(ind.hinv2(u, P), ind.hinv2(u)));
}

// Degenerate families and overload resolution for the per-row simulate().
TEST(BicopSimulate, per_row_parameters_edge_cases)
{
  // nonparametric families have no per-observation parameter vector
  Bicop tll(BicopFamily::tll);
  EXPECT_ANY_THROW(tll.simulate(Eigen::MatrixXd::Constant(5, 1, 1.0)));

  // the independence copula takes an n x 0 matrix and leaves column 1 alone
  Bicop ind(BicopFamily::indep);
  const Eigen::Index n = 20;
  Eigen::MatrixXd P(n, 0);
  Eigen::MatrixXd s = ind.simulate(P, false, { 1, 2, 3 });
  EXPECT_EQ(s.rows(), n);
  EXPECT_EQ(s.cols(), 2);
  EXPECT_TRUE(all_close(
    s, ind.simulate(static_cast<size_t>(n), false, { 1, 2, 3 }), 0.0, 0.0));
  EXPECT_ANY_THROW(ind.simulate(Eigen::MatrixXd(0, 0)));
  EXPECT_ANY_THROW(ind.simulate(Eigen::MatrixXd::Constant(5, 1, 0.5)));

  // an integral first argument must keep resolving to the fixed-parameter
  // overload, an Eigen one to the per-row overload
  Bicop g(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.5));
  EXPECT_EQ(g.simulate(10).rows(), 10);
  EXPECT_EQ(g.simulate(size_t{ 10 }, true, { 1 }).rows(), 10);
  Eigen::MatrixXd sv = g.simulate(Eigen::VectorXd::Constant(10, 0.5));
  EXPECT_EQ(sv.rows(), 10);
  EXPECT_EQ(sv.cols(), 2);
}

INSTANTIATE_TEST_SUITE_P(
  ParBicopTest,
  ParBicopTest,
  testing::Combine(testing::ValuesIn(bicop_families::parametric),
                   testing::ValuesIn(rotations)));
// Densities, h-functions and their first and second derivatives near
// independence (Clayton, Frank, Tawn), at large parameters next to the
// corners, at the independence bound of Gumbel, and at the bounds of the Tawn
// weights. References are 150-digit derivatives of the closed-form copula.
TEST(BicopNumerics, derivatives_near_independence_and_corners)
{
  using Leaves = std::vector<std::pair<std::string, std::string>>;
  auto check = [](const Bicop& cop,
                  double u1,
                  double u2,
                  const Leaves& leaves,
                  const double* ref) {
    Eigen::MatrixXd u(1, 2);
    u << u1, u2;
    for (size_t k = 0; k < leaves.size(); ++k) {
      const std::string &leaf = leaves[k].first, &d = leaves[k].second;
      double x;
      if (leaf == "pdf") {
        x = cop.pdf(u)(0);
      } else if (leaf == "hfunc1") {
        x = cop.hfunc1(u)(0);
      } else if (leaf == "hfunc2") {
        x = cop.hfunc2(u)(0);
      } else if (leaf == "pdf_deriv") {
        x = cop.pdf_deriv(u, d)(0);
      } else if (leaf == "pdf_deriv2") {
        x = cop.pdf_deriv2(u, d)(0);
      } else if (leaf == "hfunc1_deriv") {
        x = cop.hfunc1_deriv(u, d)(0);
      } else if (leaf == "hfunc1_deriv2") {
        x = cop.hfunc1_deriv2(u, d)(0);
      } else if (leaf == "hfunc2_deriv") {
        x = cop.hfunc2_deriv(u, d)(0);
      } else if (leaf == "hfunc2_deriv2") {
        x = cop.hfunc2_deriv2(u, d)(0);
      } else if (leaf == "logpdf_deriv") {
        x = cop.logpdf_deriv(u, d)(0);
      } else {
        x = cop.logpdf_deriv2(u, d)(0);
      }
      EXPECT_LE(std::fabs(x - ref[k]), 1e-10 * std::max(std::fabs(ref[k]), 1.0))
        << cop.get_family_name() << " " << cop.get_parameters().transpose()
        << " at (" << u1 << ", " << u2 << "): " << leaf << " " << d << " = "
        << x << ", reference " << ref[k];
    }
  };

  const Leaves leaves = { { "pdf", "" },
                          { "hfunc1", "" },
                          { "pdf_deriv", "par1" },
                          { "pdf_deriv", "u1" },
                          { "pdf_deriv2", "par1par1" },
                          { "pdf_deriv2", "par1u1" },
                          { "pdf_deriv2", "u1u1" },
                          { "pdf_deriv2", "u1u2" },
                          { "hfunc1_deriv", "par1" },
                          { "hfunc1_deriv", "u1" },
                          { "hfunc1_deriv2", "par1par1" },
                          { "hfunc1_deriv2", "par1u1" },
                          { "hfunc1_deriv2", "u1u1" },
                          { "logpdf_deriv", "par1" },
                          { "logpdf_deriv2", "par1par1" } };
  struct Case
  {
    BicopFamily family;
    double theta, u1, u2;
    std::array<double, 15> ref;
  };
  const std::vector<Case> cases = {
    { BicopFamily::clayton,
      1e-06,
      0.7,
      0.9,
      { 1.0000005755437285,
        0.89999993899707442,
        0.57554346062502748,
        1.2780569023644842e-06,
        -0.53579372439945949,
        1.2780573985254882,
        -1.8257941563998043e-06,
        1.5873058556382287e-06,
        -0.061002897526888741,
        -1.3546359096041336e-07,
        0.056151081221279681,
        -0.13546366178929564,
        1.9351924252765558e-07,
        0.57554312937478891,
        -0.86704330979744415 } },
    { BicopFamily::clayton,
      27.0,
      1e-06,
      1e-06,
      { 6822582.2638570182,
        0.48732730456121554,
        250150.69433867472,
        -3411291131928.5093,
        -10.993482930598331,
        -125075347169.33736,
        -2.5277667287590256e+21,
        2.5345893110228824e+21,
        0.00046336014700477961,
        -6822582.2638570182,
        -3.3882402138241284e-05,
        -250150.69433867472,
        10233873395785.527,
        0.036665104892008547,
        -0.001345941254283324 } },
    { BicopFamily::gumbel,
      49.0,
      0.9999999999,
      0.9999999999,
      { 121709556371.95468,
        0.50712319348294121,
        2500479299.6687112,
        6.0854773147746199e+20,
        -19734.360007028063,
        1.2502395463266333e+19,
        -1.4453007428936154e+34,
        1.4465178382558672e+34,
        -0.00014640192075118883,
        -121709556371.94746,
        6.0178535244453013e-06,
        -2500479299.6688614,
        -1.8256431944323862e+21,
        0.02054464229601688,
        -0.0004222444701321537 } },
    { BicopFamily::gumbel,
      1.0,
      1e-10,
      0.3,
      { 1,
        0.29999999999999999,
        1.7761745599997125,
        0,
        -16.525561691620638,
        -101499339.30637603,
        0,
        0,
        1.4210581828642188,
        0,
        0.70430469387202188,
        -159374155.07512012,
        0,
        1.7761745599997125,
        -19.680357759210811 } },
    { BicopFamily::frank,
      0.0001,
      0.9,
      0.5,
      { 0.99999999980833332,
        0.49999000000000132,
        -3.8333333327472232e-06,
        -1.9999999993500004e-09,
        -0.038333333315750007,
        -3.9999999974000002e-05,
        -4.9999999930416675e-09,
        0.00019999999976333334,
        -0.099999999960000002,
        -2.4999999990000001e-05,
        7.9999999957333348e-07,
        -0.2499999997,
        4.9999999973333341e-14,
        -3.8333333334819455e-06,
        -0.038333333337791674 } },
    { BicopFamily::frank,
      35.0,
      0.9999999999,
      0.9999999999,
      { 34.999999755000005,
        0.99999999649999971,
        0.99999998599997753,
        1224.9999828499995,
        -3.9997921781097568e-10,
        69.999998529999175,
        42874.998799499946,
        128624.99789912498,
        -1.0000000722403479e-10,
        -1.2250000906382036e-07,
        2.999792382072963e-20,
        -7.0000004873075099e-09,
        -4.2875002872212076e-06,
        0.028571428371427926,
        -0.00081632653061161436 } },
    { BicopFamily::joe,
      29.0,
      0.9999999999,
      0.999999,
      { 2.8000064845173668e-105,
        1.0000023159278152e-112,
        -2.5689012302962453e-104,
        -7.8400175079626697e-94,
        2.3568350884344002e-103,
        7.1649227871559429e-93,
        2.1168045520047267e-82,
        -2.2736050772437951e-86,
        -9.2103616197478341e-112,
        -2.8000062529243265e-101,
        8.4830564705059582e-111,
        2.5689010178182924e-100,
        7.5600162573771318e-90,
        -9.1746260035502853,
        -0.0012755102040816326 } },
    { BicopFamily::joe,
      22.75,
      0.999999,
      0.9999999999,
      { 2.1750039127171669e-80,
        1,
        -1.9932525986711961e-79,
        4.9481339012892674e-73,
        1.8266431147640521e-78,
        -4.5128996227200281e-72,
        1.1751818015224079e-65,
        -1.0762190344836535e-61,
        8.803574598434671e-91,
        -2.1750040926152538e-84,
        -8.1065952312002225e-90,
        1.9932527635363384e-83,
        -5.1656347198126862e-77,
        -9.1643632777703186,
        -0.002113885585942661 } },
  };
  for (const auto& c : cases) {
    Bicop cop(c.family, 0, Eigen::VectorXd::Constant(1, c.theta));
    check(cop, c.u1, c.u2, leaves, c.ref.data());
  }

  const Leaves tawn_leaves = { { "pdf", "" },
                               { "hfunc1", "" },
                               { "hfunc2", "" },
                               { "pdf_deriv", "par1" },
                               { "pdf_deriv", "par2" },
                               { "pdf_deriv", "par3" },
                               { "pdf_deriv", "u1" },
                               { "pdf_deriv", "u2" },
                               { "pdf_deriv2", "par1par1" },
                               { "pdf_deriv2", "par1par2" },
                               { "pdf_deriv2", "par1par3" },
                               { "pdf_deriv2", "par1u1" },
                               { "pdf_deriv2", "par1u2" },
                               { "pdf_deriv2", "par2par2" },
                               { "pdf_deriv2", "par2par3" },
                               { "pdf_deriv2", "par2u1" },
                               { "pdf_deriv2", "par2u2" },
                               { "pdf_deriv2", "par3par3" },
                               { "pdf_deriv2", "par3u1" },
                               { "pdf_deriv2", "par3u2" },
                               { "pdf_deriv2", "u1u1" },
                               { "pdf_deriv2", "u1u2" },
                               { "pdf_deriv2", "u2u2" },
                               { "hfunc1_deriv", "par1" },
                               { "hfunc1_deriv", "par2" },
                               { "hfunc1_deriv", "par3" },
                               { "hfunc1_deriv", "u1" },
                               { "hfunc1_deriv2", "par1par1" },
                               { "hfunc1_deriv2", "par1par2" },
                               { "hfunc1_deriv2", "par1par3" },
                               { "hfunc1_deriv2", "par1u1" },
                               { "hfunc1_deriv2", "par2par2" },
                               { "hfunc1_deriv2", "par2par3" },
                               { "hfunc1_deriv2", "par2u1" },
                               { "hfunc1_deriv2", "par3par3" },
                               { "hfunc1_deriv2", "par3u1" },
                               { "hfunc1_deriv2", "u1u1" },
                               { "hfunc2_deriv", "par1" },
                               { "hfunc2_deriv", "par2" },
                               { "hfunc2_deriv", "par3" },
                               { "hfunc2_deriv", "u2" },
                               { "hfunc2_deriv2", "par1par1" },
                               { "hfunc2_deriv2", "par1par2" },
                               { "hfunc2_deriv2", "par1par3" },
                               { "hfunc2_deriv2", "par1u2" },
                               { "hfunc2_deriv2", "par2par2" },
                               { "hfunc2_deriv2", "par2par3" },
                               { "hfunc2_deriv2", "par2u2" },
                               { "hfunc2_deriv2", "par3par3" },
                               { "hfunc2_deriv2", "par3u2" },
                               { "hfunc2_deriv2", "u2u2" },
                               { "logpdf_deriv", "par1" },
                               { "logpdf_deriv", "par2" },
                               { "logpdf_deriv", "par3" },
                               { "logpdf_deriv2", "par1par1" },
                               { "logpdf_deriv2", "par1par2" },
                               { "logpdf_deriv2", "par1par3" },
                               { "logpdf_deriv2", "par2par2" },
                               { "logpdf_deriv2", "par2par3" },
                               { "logpdf_deriv2", "par3par3" } };
  struct TawnCase
  {
    double psi1, psi2, theta, u1, u2;
    std::array<double, 60> ref;
  };
  const std::vector<TawnCase> tawn_cases = {
    { 1,
      0.001,
      1.0000009999999999,
      0.99999999989999999,
      0.99999899999999997,
      { 1.909086101333461,       0.99999660210992591,
        0.99999999980469045,     0.82644354954134391,
        82.642551792117729,      909084.11180797115,
        826425450.53683984,      826446.36063336837,
        -0.15026101786580556,    150.26101786580639,
        826442.65767428221,      1502610055.3157587,
        676184.35855190351,      -150261.01786580618,
        82641454.133690014,      -676184604778.92224,
        150262002.08146518,      -3979196.0451764395,
        826414473953461.88,      826445468762.68091,
        1.5024083234272197e+18,  1502619897471542,
        1502629734920.9983,      -1.4888020293894385e-06,
        -0.00090908804470767328, -2.3978868947168657,
        -9090.8796986994985,     8.2644462514596901e-07,
        -0.00082644462514597011, -1.4888008395368686,
        -8264.4455704675111,     0.8264446251459695,
        -909.08605517999877,     -826434.12823198561,
        6.3591479194079952,      -9090859803.4243832,
        -99173130035582.172,     -9.0908617660143749e-11,
        -4.4008799194110725e-09, -9.5309188411099092e-05,
        -9.0908998211191227e-05, 8.2642558630261335e-12,
        -8.2642558630261872e-09, -9.0908418707578284e-05,
        -8.2644642906343359e-05, 8.2642558630261762e-06,
        -0.0044007697035208741,  -0.0082643553048478962,
        0.00061835148724785822,  -90.908799257899148,
        -173.55354167037203,     0.43290009233427895,
        43.289064717611971,      476188.1149168667,
        -0.26611084037355576,    59.968510317210175,
        226757.74624864373,      -80582.293554654461,
        22674751.627831798,      -226757205134.11371 } },
    { 1e-08,
      1,
      60,
      0.29999999999999999,
      0.99999999989999999,
      { 8.7624721017328607e-122,
        1,
        5.2570175776139347e-124,
        -5.1698585400223884e-112,
        -1.0000000001,
        -4.1833677438998346e-121,
        1.4551078736892473e-119,
        -5.1698581125336656e-110,
        3.1019151240134329e-102,
        -3.1019151240186888e-110,
        2.4594244967991692e-111,
        -8.5851364547665584e-110,
        3.0502162863948623e-100,
        -2.0000001657807421e-10,
        -2.5012581742424209e-119,
        8.7306472421502776e-118,
        1.0000000002,
        1.9971936731948579e-120,
        -6.9226886608057024e-119,
        2.4594242934326453e-109,
        2.4081675141929951e-117,
        -8.5851357448730506e-108,
        2.9985174573314323e-98,
        8.6164316125331811e-124,
        1.000000082790371e-10,
        6.9966203520020665e-133,
        -2.4251799900210951e-131,
        -5.1698589675199083e-114,
        5.1698589675285253e-122,
        -4.1134018863040442e-123,
        1.4308561941124462e-121,
        1.0000001655807488e-20,
        4.1833680898310617e-131,
        -1.4551079940150824e-129,
        -3.3519784650792465e-132,
        1.157823505524268e-130,
        -4.0136128555421004e-129,
        -3.1016403707922213e-114,
        -0.30000000002999999,
        -2.5185303314627571e-123,
        -3.1016401143217068e-112,
        1.8609842224753329e-104,
        -1.8609842224784862e-112,
        1.4806758779854127e-113,
        1.8299676674498069e-102,
        -6.0000004973422256e-11,
        -1.505861181302601e-121,
        0.30000000005999999,
        1.2065767208974934e-122,
        1.4806757555503037e-111,
        1.7989511175569105e-100,
        -5900000000,
        -1.1412304524224854e+121,
        -4.7741866625430216,
        5.9e+17,
        -6.7332596692926643e+130,
        -100000000,
        -1.3024069455364307e+242,
        -5.4484472048433679e+121,
        -0.00027589872799681171 } },
  };
  for (const auto& c : tawn_cases) {
    Eigen::VectorXd par(3);
    par << c.psi1, c.psi2, c.theta;
    check(
      Bicop(BicopFamily::tawn, 0, par), c.u1, c.u2, tawn_leaves, c.ref.data());
  }

  const Leaves bb_leaves = { { "pdf", "" },
                             { "hfunc1", "" },
                             { "hfunc2", "" },
                             { "pdf_deriv", "par1" },
                             { "pdf_deriv", "par2" },
                             { "pdf_deriv", "u1" },
                             { "pdf_deriv2", "par1par1" },
                             { "pdf_deriv2", "par1par2" },
                             { "pdf_deriv2", "par2par2" },
                             { "pdf_deriv2", "par1u1" },
                             { "pdf_deriv2", "par2u1" },
                             { "pdf_deriv2", "u1u1" },
                             { "pdf_deriv2", "u1u2" },
                             { "hfunc1_deriv", "par1" },
                             { "hfunc1_deriv", "par2" },
                             { "hfunc1_deriv", "u1" },
                             { "hfunc1_deriv2", "par1par1" },
                             { "hfunc1_deriv2", "par1par2" },
                             { "hfunc1_deriv2", "par2par2" },
                             { "hfunc1_deriv2", "par1u1" },
                             { "hfunc1_deriv2", "par2u1" },
                             { "hfunc1_deriv2", "u1u1" },
                             { "logpdf_deriv", "par1" },
                             { "logpdf_deriv", "par2" },
                             { "logpdf_deriv2", "par1par1" },
                             { "logpdf_deriv2", "par1par2" },
                             { "logpdf_deriv2", "par2par2" } };
  struct BbCase
  {
    BicopFamily family;
    double theta, delta, u1, u2;
    std::array<double, 27> ref;
  };
  const std::vector<BbCase>
    bb_cases = {
      { BicopFamily::bb1,
        1e-08,
        1.5,
        0.0001,
        0.3,
        { 0.9223588424277822,  0.7383385363640758,  8.898252732612834e-05,
          -5.641118231161896,  -1.0459877495389447, 362.45390134746725,
          10.881502396670294,  -2.2422453100647126, -0.7829068428792286,
          7250.9753144087435,  778.3733365793623,   -3184823.4447419494,
          -470.9551584524227,  2.1307682793958653,  0.5806853909005676,
          -130.8710427732263,  -13.84481109783408,  -3.1171990004045362,
          -1.1520075914680454, -1906.9356499900007, -30.64344735428235,
          1106014.7486277346,  -6.115969156118951,  -1.1340355850937076,
          -25.607606958010468, -9.366716863886538,  -2.1348460944392693 } },
      { BicopFamily::bb1,
        0.0001,
        7.0,
        0.01,
        0.9,
        { 3.6636702665235364e-10,  0.9999999999950371,
          1.5906293412273636e-12,  -5.9583908547368035e-09,
          -1.3495030465338954e-09, 5.224817834308668e-08,
          9.264843837916336e-08,   2.114275499757588e-08,
          4.967600176166875e-09,   -7.109895309783276e-07,
          -1.8417169582192694e-07, 3.403056974944796e-06,
          -3.3640703386020167e-06, 8.097548169547699e-11,
          1.8989734231166962e-11,  -7.077684873378238e-10,
          -1.263564169664973e-09,  -2.9893665166549846e-10,
          -7.271814450053722e-11,  9.668549087555057e-09,
          2.595951263497788e-09,   -4.60987648547161e-08,
          -16.263447366377576,     -3.683472988453301,
          -11.615504031677554,     -2.196750012817089,
          -0.008892294718590028 } },
      { BicopFamily::bb6,
        1.000001,
        1.000001,
        0.0001,
        0.5,
        { 1.0000001875190527,     0.5000015660971098,   0.00010000001591043316,
          0.3068492108222281,     -0.11933776482512942, 0.0003101151668884684,
          -0.9057008851537064,    -2.7016639791289045,  -8.904270924595883,
          0.0009600575847810983,  310.11811632517333,   -2.794805014261784,
          0.0024704974063191523,  0.34654826674494293,  1.2195477622400392,
          -0.0004010458675791883, -0.24022718989140082, -0.08143496267874963,
          -1.7588085261581767,    -0.249975941666462,   -400.7954350461485,
          3.548384918460994,      0.30684915328216555,  -0.11933774244702901,
          -0.9998571181875482,    -2.6650447872910537,  -8.9185107516481 } },
      { BicopFamily::bb6,
        6.0,
        8.0,
        1e-06,
        0.9999,
        { 2.612933132653022e-195,   1.0,
          1.6514744707296785e-201,  -1.9182567800152334e-193,
          -1.507567324940918e-193,  1.6011670128481363e-189,
          1.408256276673024e-191,   1.1043614927236471e-191,
          8.698107595282579e-192,   -1.1752505996318188e-187,
          -9.21569762719812e-188,   -4.826223836984359e-184,
          -7.525484960387069e-184,  4.0054409761863403e-199,
          3.1475697736595163e-199,  -3.3357646100999163e-195,
          -2.947218712989099e-197,  -2.3109945198280666e-197,
          -1.8199746734511533e-197, 2.453998356916186e-193,
          1.9241067114286884e-193,  1.0054632993716306e-189,
          -73.41392537158215,       -57.69636069523986,
          -0.04333919813176042,     -9.196018469848944,
          -0.002763152351088907 } },
      { BicopFamily::bb7,
        6.0,
        0.01,
        0.99,
        0.95,
        { 0.03199624577478243,     0.0003199829292850559,
          0.9999466697951981,      -0.045090737246710734,
          1.0005331743131278e-10,  -15.995870495881139,
          0.062254790726600284,    -4.6083589992299416e-10,
          -1.0937366523523634e-17, 19.33935453472695,
          -5.0058646327661876e-08, 6395.870812735889,
          -1919.0089763153144,     -0.0005149657469196675,
          -4.999466673760059e-12,  -0.15998122584423535,
          0.0008287198633552324,   2.3022554312184202e-11,
          7.81183347208994e-20,    0.22545367278683173,
          2.499413393197758e-09,   63.98122838033765,
          -1.4092508716209642,     3.1270330317992785e-09,
          -0.040297541450156724,   -9.99603757814685e-09,
          -3.5161114310914636e-16 } },
      { BicopFamily::bb7,
        1.0001,
        25.0,
        1e-06,
        0.3,
        { 1.023280412558842e-135,   1.0,
          3.935693894638732e-143,   4.098243448069623e-135,
          -1.2865765450310052e-134, 2.558201031269589e-128,
          1.6133218252847996e-134,  -5.135579611055866e-134,
          1.6176052001213347e-133,  1.0245607344497687e-127,
          -3.206208558292111e-127,  6.13968247471547e-121,
          -2.2170693304698385e-126, -5.149968162027454e-137,
          1.5488328598277066e-136,  -3.0698992325927626e-130,
          -2.127517623967457e-136,  6.47508558160623e-136,
          -1.953553574546273e-135,  -1.2874918874199162e-129,
          3.859802552445891e-129,   -7.367758157824771e-123,
          4.005005273013531,        -12.573059439433205,
          -0.273892046915226,       0.16775690923188238,
          -0.0014792899408170232 } },
      { BicopFamily::bb8,
        8.0,
        0.999999,
        0.9988,
        0.9907,
        { 0.00045046585366929296, 5.985404613206647e-07,
          0.9999999323738088,     -0.0008577365092216839,
          -2.2380777871706115,    -2.6255291014418596,
          0.0016240311605393912,  3.9349011139921712,
          8979.586076040732,      4.624219577457268,
          10858.455056423501,     13116.709469710773,
          -2258.2761301865276,    -1.2251927162673858e-06,
          -0.0030381188253462963, -0.003488578602780976,
          2.507929186689125e-06,  0.005784912251676074,
          12.570890081227766,     0.00664263719107904,
          14.802866495056332,     17.42836599078,
          -1.9041099391550917,    -4968.362793628491,
          -0.020408765216995972,  -725.1272044283056,
          -4750629.40631941 } },
      { BicopFamily::bb8,
        3.0,
        0.0001,
        0.2,
        0.6,
        { 0.9999879997066446,      0.6000144011200548,
          0.19999679980798585,     -6.000176035380853e-06,
          -0.12000586732598353,    4.000560057710109e-05,
          -2.9360158365168804e-11, -0.060003521061474156,
          -0.0586798541735763,     2.000544054551752e-05,
          0.40011201731337726,     -1.5999295791763976e-08,
          0.00039999999896517035,  7.200556814456353e-06,
          0.14402240164359362,     -4.800095993982996e-05,
          -3.2153178795349075e-12, 0.07201113643367811,
          0.2240328726083635,      -2.4000191900401986e-05,
          -0.48001919819479816,    -9.600614433126867e-09,
          -6.000248040117539e-06,  -0.12000730744887769,
          -6.536348724284463e-11,  -0.0600049612035816,
          -0.0730823121986203 } },
    };
  for (const auto& c : bb_cases) {
    Eigen::VectorXd par(2);
    par << c.theta, c.delta;
    check(Bicop(c.family, 0, par), c.u1, c.u2, bb_leaves, c.ref.data());
  }
}

TEST(BicopNumerics, cdf_near_corners_and_bounds)
{
  struct Case
  {
    BicopFamily family;
    std::vector<double> par;
    double u1, u2, ref;
  };
  // 120-digit references near the corners, near independence and at large
  // parameters
  const std::vector<Case> cases = {
    { BicopFamily::clayton, { 1e-08 }, 0.7, 0.7, 0.4900000006233633 },
    { BicopFamily::clayton, { 1e-10 }, 1e-4, 1e-4, 1.0000000084830371e-08 },
    { BicopFamily::gumbel, { 50 }, 1 - 1e-10, 1 - 1e-10, 0.999999999898604 },
    { BicopFamily::frank, { 35 }, 1 - 1e-10, 1 - 1e-10, 0.9999999998 },
    { BicopFamily::frank, { -35 }, 1e-4, 1 - 1e-6, 9.999650617878893e-05 },
    { BicopFamily::joe, { 30 }, 1e-10, 1e-10, 2.9999999913000004e-19 },
    { BicopFamily::bb1, { 0, 1.5 }, 0.3, 0.3, 0.1479046164950523 },
    { BicopFamily::bb1, { 7, 7 }, 1e-10, 0.3, 1e-10 },
    { BicopFamily::bb6, { 6, 1 }, 1e-10, 1e-10, 5.999999997e-20 },
    { BicopFamily::bb7, { 6, 25 }, 0.9999, 0.9999, 0.999887753795169 },
    { BicopFamily::bb7, { 6, 0.01 }, 1e-10, 1e-10, 2.4973719747948276e-18 },
    { BicopFamily::bb8, { 8, 1 }, 0.99, 0.99, 0.9890949226733474 },
    { BicopFamily::bb8, { 3, 1e-4 }, 0.9, 0.9, 0.8100008101147612 },
    { BicopFamily::tawn, { 1, 1, 60 }, 0.01, 1e-6, 1e-06 },
  };
  for (const auto& c : cases) {
    Eigen::MatrixXd u(1, 2);
    u << c.u1, c.u2;
    Bicop cop(c.family,
              0,
              Eigen::Map<const Eigen::VectorXd>(
                c.par.data(), static_cast<Eigen::Index>(c.par.size())));
    const double x = cop.cdf(u)(0);
    EXPECT_LE(std::fabs(x - c.ref), 1e-13 * c.ref)
      << cop.get_family_name() << " " << cop.get_parameters().transpose()
      << " at (" << c.u1 << ", " << c.u2 << "): " << x << ", reference "
      << c.ref;
  }
}
}

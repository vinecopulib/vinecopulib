// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "include/kernel_test.hpp"
#include "include/r_parity.hpp"
#include "include/test_utils.hpp"
#include <cmath>
#include <limits>
#include <map>
#include <tuple>
#include <vinecopulib/bicop/tll.hpp>

namespace test_bicop_kernel {
using namespace vinecopulib;
using test_utils::all_close;

TEST_P(TrafokernelTest, sanity_checks)
{
  auto values = bicop_.get_parameters();
  EXPECT_ANY_THROW(bicop_.set_parameters(values.block(0, 0, 30, 1)));
  EXPECT_ANY_THROW(bicop_.set_parameters(values.block(0, 0, 1, 30)));
  EXPECT_NO_THROW(bicop_.set_parameters(values.block(0, 0, 10, 10)));
  EXPECT_ANY_THROW(bicop_.set_parameters(values.block(0, 0, 2, 2)));
  EXPECT_ANY_THROW(bicop_.set_parameters(-1 * values));
}

TEST_P(TrafokernelTest, fit)
{
  bicop_.fit(u, controls);
  EXPECT_EQ(bicop_.get_parameters().rows(), 30);
  EXPECT_EQ(bicop_.get_parameters().cols(), 30);

  // make sure that npars are copied
  auto bicop_cpy = bicop_;
  EXPECT_GT(bicop_cpy.get_npars(), 1.0);

  // catches bugs when n < (grid size)^2
  controls.set_weights(Eigen::VectorXd::Constant(20, 1.0));
  bicop_.fit(u.topRows(20), controls);

  controls.set_nonparametric_grid_size(10);
  bicop_.fit(u, controls);
  EXPECT_EQ(bicop_.get_parameters().rows(), 10);
  EXPECT_EQ(bicop_.get_parameters().cols(), 10);
}

TEST_P(TrafokernelTest, serialization)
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

TEST_P(TrafokernelTest, eval_funcs)
{
  bicop_.fit(u, controls);

  EXPECT_GE(bicop_.pdf(u).minCoeff(), 0.0);
  EXPECT_GE(bicop_.cdf(u).minCoeff(), 0.0);
  EXPECT_GE(bicop_.hfunc1(u).minCoeff(), 0.0);
  EXPECT_GE(bicop_.hfunc2(u).minCoeff(), 0.0);
  EXPECT_GE(bicop_.hinv1(u).minCoeff(), 0.0);
  EXPECT_GE(bicop_.hinv2(u).minCoeff(), 0.0);
  EXPECT_LE(bicop_.cdf(u).maxCoeff(), 1.0);
  EXPECT_LE(bicop_.hfunc1(u).maxCoeff(), 1.0);
  EXPECT_LE(bicop_.hfunc2(u).maxCoeff(), 1.0);
  EXPECT_LE(bicop_.hinv1(u).maxCoeff(), 1.0);
  EXPECT_LE(bicop_.hinv2(u).maxCoeff(), 1.0);
  EXPECT_GE(bicop_.get_npars(), 0.0);
  EXPECT_LE(bicop_.get_npars(), 100.0);
  EXPECT_NEAR(bicop_.get_loglik(), bicop_.loglik(u), 1e-5);

  u(0, 0) = std::numeric_limits<double>::quiet_NaN();
  u(1, 1) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_NO_THROW(bicop_.pdf(u.block(0, 0, 10, 2)));
  EXPECT_TRUE(bicop_.pdf(u.block(0, 0, 1, 2)).array().isNaN()(0));
  EXPECT_NO_THROW(bicop_.cdf(u.block(0, 0, 10, 2)));
  EXPECT_TRUE(bicop_.cdf(u.block(0, 0, 1, 2)).array().isNaN()(0));
  EXPECT_NO_THROW(bicop_.hfunc1(u.block(0, 0, 10, 2)));
  EXPECT_TRUE(bicop_.hfunc1(u.block(0, 0, 1, 2)).array().isNaN()(0));
  EXPECT_NO_THROW(bicop_.hinv1(u.block(0, 0, 10, 2)));
  EXPECT_TRUE(bicop_.hinv1(u.block(0, 0, 1, 2)).array().isNaN()(0));
  EXPECT_NO_THROW(bicop_.hfunc2(u.block(0, 0, 10, 2)));
  EXPECT_TRUE(bicop_.hfunc2(u.block(0, 0, 1, 2)).array().isNaN()(0));
  EXPECT_NO_THROW(bicop_.hinv2(u.block(0, 0, 10, 2)));
  EXPECT_TRUE(bicop_.hinv2(u.block(0, 0, 1, 2)).array().isNaN()(0));
  EXPECT_NO_THROW(bicop_.loglik(u.block(0, 0, 10, 2)));
}

TEST_P(TrafokernelTest, select)
{
  auto newcop = Bicop(u, controls);
  EXPECT_NEAR(newcop.loglik(u), newcop.get_loglik(), 1e-5);
  EXPECT_EQ(newcop.get_family(), BicopFamily::tll);
}

TEST_P(TrafokernelTest, flip)
{
  auto pdf = bicop_.pdf(u);
  u.col(0).swap(u.col(1));
  bicop_.flip();
  auto pdf_flipped = bicop_.pdf(u);
  EXPECT_TRUE(all_close(pdf, pdf_flipped, 1e-10, 1e-10));
}

TEST_P(TrafokernelTest, tau)
{
  double tau = bicop_.parameters_to_tau(bicop_.get_parameters());
  EXPECT_GE(tau, -1.0);
  EXPECT_LE(tau, 1.0);
}

TEST_P(TrafokernelTest, reset)
{
  // this is essentially what we do when converting between C++ and R objects
  auto cop = Bicop(u, controls);
  auto cop_new = Bicop(BicopFamily::tll, 0, cop.get_parameters());
  EXPECT_EQ(cop.get_parameters(), cop_new.get_parameters());
  EXPECT_EQ(cop.get_family(), cop_new.get_family());
  EXPECT_EQ(cop.get_rotation(), cop_new.get_rotation());
  EXPECT_NEAR(cop.loglik(u), cop_new.loglik(u), 1e-8);
}

INSTANTIATE_TEST_SUITE_P(TrafokernelTest,
                         TrafokernelTest,
                         ::testing::Values("constant", "linear", "quadratic"));

// Golden-value regression guards: fixed-seed fits and evaluations pinned to
// the current implementation. Floating-point reassociation stays well within
// the 1e-8 tolerances; anything larger signals an unintended behavior change.
// Re-baselined when the margin normalization and the conditional cdf changed.
namespace {

//! The grid a TLL fit stores its density on: `KernelBicop::make_normal_grid`
//! with the endpoint snapping `InterpolationGrid`'s constructor applies.
Eigen::VectorXd
tll_grid_points(int m)
{
  Eigen::VectorXd z(m);
  for (int i = 0; i < m; ++i) {
    z(i) = -3.25 + i * (6.5 / (m - 1));
  }
  Eigen::VectorXd g = tools_stats::pnorm(z);
  g(0) = 0.0;
  g(m - 1) = 1.0;
  return g;
}

//! Weights such that `v.dot(w)` is the trapezoid integral over [0, 1] of the
//! piecewise linear function through `(g, v)` -- exact, since that is what the
//! grid interpolates.
Eigen::VectorXd
tll_grid_weights(const Eigen::VectorXd& g)
{
  const int m = static_cast<int>(g.size());
  Eigen::VectorXd w(m);
  w(0) = (g(1) - g(0)) / 2.0;
  w.segment(1, m - 2) = (g.tail(m - 2) - g.head(m - 2)) / 2.0;
  w(m - 1) = (g(m - 1) - g(m - 2)) / 2.0;
  return w;
}

Bicop
fit_tll(double rho, size_t n, int seed = 5)
{
  Bicop gauss(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, rho));
  FitControlsBicop controls({ BicopFamily::tll });
  Bicop tll(BicopFamily::tll);
  tll.fit(gauss.simulate(n, false, { seed }), controls);
  return tll;
}

} // namespace

// A fitted grid must be a copula density: both margins integrate to one. The
// margins are checked separately and against each other, because rescaling
// rows and then columns satisfies one of them exactly and leaves the other
// carrying the entire residual.
TEST(test_bicop_kernel_margins, both_margins_are_uniform)
{
  const Eigen::VectorXd g = tll_grid_points(30);
  const Eigen::VectorXd w = tll_grid_weights(g);
  for (double rho : { 0.3, 0.7, 0.9 }) {
    const Eigen::MatrixXd v = fit_tll(rho, 1000).get_parameters();
    const double r1 = ((v * w).array() - 1.0).abs().maxCoeff();
    const double r2 = ((v.transpose() * w).array() - 1.0).abs().maxCoeff();
    EXPECT_LT(r1, 1e-5) << "rho = " << rho;
    EXPECT_LT(r2, 1e-5) << "rho = " << rho;
    EXPECT_LT(std::max(r1, r2), 10.0 * std::min(r1, r2))
      << "margins are not equally accurate at rho = " << rho << ": " << r1
      << " vs " << r2;
  }
}

// Fitting (u1, u2) and fitting (u2, u1) must give transposed grids, or a vine
// that reuses a pair copula in the opposite orientation gets a different model
// from one that refits it.
TEST(test_bicop_kernel_margins, fit_does_not_depend_on_argument_order)
{
  for (double rho : { 0.3, 0.7, 0.9 }) {
    Bicop gauss(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, rho));
    Eigen::MatrixXd u = gauss.simulate(1000, false, { 5 });
    Eigen::MatrixXd u_swapped = u;
    u_swapped.col(0).swap(u_swapped.col(1));

    FitControlsBicop controls({ BicopFamily::tll });
    Bicop a(BicopFamily::tll);
    a.fit(u, controls);
    Bicop b(BicopFamily::tll);
    b.fit(u_swapped, controls);
    b.flip();

    EXPECT_TRUE(all_close(a.get_parameters(), b.get_parameters(), 1e-12, 1e-12))
      << "rho = " << rho;
  }
}

// `flip` transposes without renormalizing, which is only correct if the two
// margins are interchangeable.
TEST(test_bicop_kernel_margins, flip_is_an_involution)
{
  Bicop tll = fit_tll(0.7, 1000);
  const Eigen::MatrixXd before = tll.get_parameters();
  tll.flip();
  tll.flip();
  EXPECT_EQ(before, tll.get_parameters());
}

// The default grid is already uniform, so normalizing it must be a no-op.
TEST(test_bicop_kernel_margins, independence_grid_is_exactly_uniform)
{
  const Eigen::MatrixXd v = Bicop(BicopFamily::tll).get_parameters();
  EXPECT_EQ(v, Eigen::MatrixXd::Constant(v.rows(), v.cols(), 1.0));
}

// `hfunc1` must be the conditional cdf of the density the same object reports.
// It used to floor the interpolated density at 1e-4 while `pdf` floored it at
// 1e-20, which on a strongly dependent fit moves the h-function by ~1e-4.
TEST(test_bicop_kernel_margins, hfunc1_is_the_conditional_cdf_of_the_pdf)
{
  const int m = 30;
  const Eigen::VectorXd g = tll_grid_points(m);
  for (double rho : { 0.3, 0.7, 0.9 }) {
    const Bicop tll = fit_tll(rho, 1000);
    for (double u1 : { 0.1, 0.5, 0.9 }) {
      // hfunc1 conditions on the first argument and integrates the second;
      // the density is piecewise linear in u2 along a fixed u1, so trapezoid
      // integration over the grid knots is exact
      Eigen::MatrixXd line(m, 2);
      line.col(0).setConstant(u1);
      line.col(1) = g;
      const Eigen::VectorXd c = tll.pdf(line);

      Eigen::VectorXd cum(m);
      cum(0) = 0.0;
      for (int k = 0; k < m - 1; ++k) {
        cum(k + 1) = cum(k) + (c(k + 1) + c(k)) * (g(k + 1) - g(k)) / 2.0;
      }
      for (int k = 1; k < m - 1; ++k) {
        Eigen::MatrixXd probe(1, 2);
        probe << u1, g(k);
        EXPECT_NEAR(tll.hfunc1(probe)(0), cum(k) / cum(m - 1), 1e-8)
          << "rho = " << rho << ", u1 = " << u1 << ", knot " << k;
      }
    }
  }
}

namespace {

Bicop
fit_tll(const Eigen::MatrixXd& u,
        const std::string& method,
        double mult,
        const Eigen::VectorXd& weights = Eigen::VectorXd(),
        const std::vector<std::string>& var_types = { "c", "c" },
        size_t grid_size = 30)
{
  FitControlsBicop controls({ BicopFamily::tll });
  controls.set_nonparametric_grid_size(grid_size);
  controls.set_nonparametric_method(method);
  controls.set_nonparametric_mult(mult);
  if (weights.size() > 0) {
    controls.set_weights(weights);
  }
  Bicop tll(BicopFamily::tll);
  tll.set_var_types(var_types);
  tll.fit(u, controls);
  return tll;
}

//! The largest distance of either margin of a fit from uniform.
double
margin_error(const Bicop& tll)
{
  const Eigen::MatrixXd v = tll.get_parameters();
  const Eigen::VectorXd w =
    tll_grid_weights(tll_grid_points(static_cast<int>(v.rows())));
  return std::max(((v * w).array() - 1.0).abs().maxCoeff(),
                  ((v.transpose() * w).array() - 1.0).abs().maxCoeff());
}

} // namespace

// Lines of the grid far from all observations have next to no mass, and the
// local covariances there are close to singular. Neither may let the last
// digits of the bandwidth decide the fit.
TEST(test_bicop_kernel_margins, rounding_does_not_decide_a_fit)
{
  const auto u = tools_stats::to_pseudo_obs(
    Bicop(BicopFamily::clayton, 90, Eigen::MatrixXd::Constant(1, 1, 8.0))
      .simulate(100, false, { 7 }));
  for (const std::string method : { "constant", "linear", "quadratic" }) {
    for (double mult : { 1.0, 0.25, 0.05, 0.01 }) {
      const std::string where = method + ", " + std::to_string(mult);
      const Bicop tll = fit_tll(u, method, mult);
      EXPECT_LT(margin_error(tll), 1e-12) << where;
      for (double change : { -1e-13, -3e-14, 3e-14, 1e-13 }) {
        const Bicop other = fit_tll(u, method, mult * (1.0 + change));
        const Eigen::MatrixXd moved =
          other.get_parameters() - tll.get_parameters();
        EXPECT_LT(moved.cwiseAbs().maxCoeff(), 1e-7) << where;
        EXPECT_NEAR(other.get_npars(), tll.get_npars(), 1e-7) << where;
        EXPECT_NEAR(other.get_loglik(), tll.get_loglik(), 1e-7) << where;
      }
    }
  }
}

// Bandwidths below the spacing of the grid leave next to no mass between
// neighboring nodes, and the scalings that make the margins uniform are far
// from one.
TEST(test_bicop_kernel_margins, margins_are_uniform_on_coarse_grids)
{
  for (const auto& [rho, seed] : { std::pair(0.99, 11), std::pair(-0.95, 1) }) {
    const auto u = tools_stats::to_pseudo_obs(
      Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, rho))
        .simulate(100, false, { seed }));
    for (const std::string method : { "constant", "linear", "quadratic" }) {
      for (size_t grid_size : { 5, 10, 20 }) {
        for (double mult : { 0.1, 0.05 }) {
          const Bicop tll = fit_tll(
            u, method, mult, Eigen::VectorXd(), { "c", "c" }, grid_size);
          EXPECT_LT(margin_error(tll), 1e-12)
            << method << ", " << rho << ", " << grid_size << ", " << mult;
        }
      }
    }
  }
}

// Where no grid point is near an observation, the data say nothing about any
// line of the grid, and the fit is the independence copula.
TEST(test_bicop_kernel_margins, a_grid_without_observations_is_uniform)
{
  const auto u = tools_stats::to_pseudo_obs(
    tools_stats::simulate_uniform(50, 2, false, { 1 }));
  for (const std::string method : { "constant", "linear", "quadratic" }) {
    const Bicop tll = fit_tll(u, method, 1e-7);
    EXPECT_LT((tll.get_parameters().array() - 1.0).abs().maxCoeff(), 1e-12)
      << method;
    EXPECT_NEAR(tll.get_loglik(), 0.0, 1e-10) << method;
    EXPECT_NEAR(tll.get_npars(), 1.3 * 50, 1e-10) << method;
  }
}

// Observations on a line leave no local covariance across it.
TEST(test_bicop_kernel_margins, perfect_dependence_is_a_ridge)
{
  for (int n : { 10, 100, 1000 }) {
    Eigen::MatrixXd up(n, 2);
    up.col(0) = Eigen::VectorXd::LinSpaced(n, 1.0, n) / (n + 1.0);
    up.col(1) = up.col(0);
    Eigen::MatrixXd down = up;
    down.col(1) = up.col(0).reverse();
    const double constant = fit_tll(up, "constant", 1.0).get_loglik();
    const Bicop ridge = fit_tll(up, "quadratic", 1.0);
    EXPECT_GT(ridge.get_loglik(), constant) << n;
    // the density of a ridge is only bounded by the grid
    EXPECT_LT(ridge.get_loglik(), n * std::log(1.0 / 2.8e-4)) << n;
    EXPECT_NEAR(
      fit_tll(down, "quadratic", 1.0).get_loglik(), ridge.get_loglik(), 1e-6)
      << n;
    EXPECT_LT(margin_error(ridge), 1e-12) << n;
    // next to all conditional mass is within two cells of the grid
    Eigen::MatrixXd line = Eigen::MatrixXd::Constant(2, 2, 0.5);
    line.col(1) << 0.5 - 0.14, 0.5 + 0.14;
    const Eigen::VectorXd h = ridge.hfunc1(line);
    EXPECT_NEAR(h(0), 0.0, 1e-6) << n;
    EXPECT_NEAR(h(1), 1.0, 1e-6) << n;
  }
}

// Every fit is a copula: positive, with proper conditional distributions that
// invert, and the same after a round trip through JSON.
TEST(test_bicop_kernel_margins, unresolved_fits_are_copulas)
{
  const Eigen::MatrixXd sample =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, -0.95))
      .simulate(100, false, { 3 });
  const auto u = tools_stats::to_pseudo_obs(sample);
  const Eigen::VectorXd weights =
    0.1 + tools_stats::simulate_uniform(100, 1, false, { 4 }).array();
  // both variables on five atoms
  Eigen::MatrixXd atoms(100, 4);
  atoms.leftCols(2) = (sample.array() * 5.0).ceil() / 5.0;
  atoms.rightCols(2) = (sample.array() * 5.0).floor() / 5.0;

  const Eigen::VectorXd levels = Eigen::VectorXd::LinSpaced(101, 0.0, 1.0);
  for (const std::string method : { "constant", "linear", "quadratic" }) {
    for (double mult : { 1.0, 0.1, 0.01 }) {
      std::vector<Bicop> fits = {
        fit_tll(u, method, mult),
        fit_tll(u, method, mult, weights),
        fit_tll(atoms, method, mult, Eigen::VectorXd(), { "d", "d" })
      };
      for (size_t i = 0; i < fits.size(); ++i) {
        const std::string where =
          method + ", " + std::to_string(mult) + ", " + std::to_string(i);
        EXPECT_TRUE(std::isfinite(fits[i].get_loglik())) << where;
        EXPECT_TRUE(std::isfinite(fits[i].get_npars())) << where;
        EXPECT_LT(margin_error(fits[i]), 1e-12) << where;

        // evaluate the fitted grid itself
        Bicop tll = fits[i];
        tll.set_var_types({ "c", "c" });
        const Eigen::MatrixXd grid = tll.get_parameters();
        EXPECT_TRUE(grid.allFinite()) << where;
        EXPECT_GT(grid.minCoeff(), 0.0) << where;
        const Bicop copy(tll.to_json());
        EXPECT_EQ(copy.get_parameters(), grid) << where;

        for (double given : { 1e-4, 0.02, 0.3, 0.5, 0.98 }) {
          Eigen::MatrixXd line(levels.size(), 2);
          line.col(0).setConstant(given);
          line.col(1) = levels;
          const Eigen::VectorXd h = tll.hfunc1(line);
          // arguments are kept 1e-10 from the ends, where the density is at
          // most the inverse of the grid's smallest weight, 3500
          EXPECT_LT(h(0), 1e-6) << where;
          EXPECT_GT(h(h.size() - 1), 1.0 - 1e-6) << where;
          EXPECT_GE((h.tail(100) - h.head(100)).minCoeff(), 0.0) << where;
          Eigen::MatrixXd inverse = line;
          inverse.col(1) = tll.hinv1(line);
          const Eigen::VectorXd error = tll.hfunc1(inverse) - levels;
          EXPECT_LT(error.segment(1, 99).cwiseAbs().maxCoeff(), 1e-9) << where;
        }
      }
    }
  }
}

namespace {

// The probability of a rectangle, from `(grid_points, values)` alone: the
// four-corner definition `C(u1, u2) = M(u1, u2) * u2 / M(1, u2)` for the
// interpolant's mass `M`, evaluated in `long double`.
//
// Differencing four corners of an order-one function costs an absolute `eps`
// whatever the summation accuracy, so a `double` evaluation of this cannot
// serve as truth for a route that avoids that difference -- it would carry the
// very error being measured, and correlate with the route it is meant to judge.
// The caller therefore requires a `long double` wider than `double`, which
// x86-64 has (64-bit mantissa) and arm64 and MSVC do not.
long double
rect_prob_reference(const Eigen::VectorXd& g,
                    const Eigen::MatrixXd& v,
                    double a1,
                    double b1,
                    double a2,
                    double b2)
{
  using ld = long double;
  const int m = static_cast<int>(g.size());
  auto mass = [&](ld x, ld y) {
    ld total = 0.0L;
    for (int i = 0; i + 1 < m && x > static_cast<ld>(g(i)); ++i) {
      const ld hx = static_cast<ld>(g(i + 1)) - static_cast<ld>(g(i));
      const ld sx = (std::min<ld>(x, g(i + 1)) - g(i)) / hx;
      for (int j = 0; j + 1 < m && y > static_cast<ld>(g(j)); ++j) {
        const ld hy = static_cast<ld>(g(j + 1)) - static_cast<ld>(g(j));
        const ld sy = (std::min<ld>(y, g(j + 1)) - g(j)) / hy;
        total += hx * hy *
                 ((sx - sx * sx / 2) * (sy - sy * sy / 2) * v(i, j) +
                  (sx * sx / 2) * (sy - sy * sy / 2) * v(i + 1, j) +
                  (sx - sx * sx / 2) * (sy * sy / 2) * v(i, j + 1) +
                  (sx * sx / 2) * (sy * sy / 2) * v(i + 1, j + 1));
      }
    }
    return total;
  };
  auto cdf = [&](ld x, ld y) {
    return (x <= 0.0L || y <= 0.0L) ? 0.0L : mass(x, y) * y / mass(1.0L, y);
  };
  return (cdf(b1, b2) + cdf(a1, a2)) - (cdf(a1, b2) + cdf(b1, a2));
}

} // namespace

// A mixed-discrete density is a rectangle probability divided by the atom's
// area, so it amplifies any absolute error in the corners by the reciprocal of
// that area. For a kernel pair the probability is a sum of nonnegative hat
// weights against a nonnegative grid, which costs one power of the atom width
// instead of two -- and the density is what the fit and every vine evaluation
// consume, so the difference is not academic.
TEST(test_bicop_kernel_accuracy, discrete_density_beats_a_cdf_difference)
{
  if (std::numeric_limits<long double>::digits <=
      std::numeric_limits<double>::digits) {
    GTEST_SKIP() << "needs a long double wider than double for the reference";
  }

  const Bicop tll = fit_tll(0.7, 1000);
  const Eigen::MatrixXd v = tll.get_parameters();
  const Eigen::VectorXd g = tll_grid_points(static_cast<int>(v.rows()));

  Bicop dd = tll;
  dd.set_var_types({ "d", "d" });

  // Dyadic atoms, so every bound is exactly representable and the reference
  // sees the same rectangle the library does. Widths start at 1/64: at 1/8 both
  // routes sit on the rounding floor of the corners themselves and the ratio
  // between them is noise, so there is nothing there to assert.
  for (int k : { 64, 512, 4096 }) {
    const double w = 1.0 / k;
    const int step = std::max(1, k / 12);
    double worst_exact = 0.0;
    double worst_corners = 0.0;
    for (int i = step; i < k; i += step) {
      for (int j = step; j < k; j += step) {
        const double b1 = i * w, a1 = b1 - w, b2 = j * w, a2 = b2 - w;
        // away from the boundary, where the atom stops being the small quantity
        if (a1 < 0.1 || b1 > 0.9 || a2 < 0.1 || b2 > 0.9) {
          continue;
        }
        // the density is the absolute value of the rectangle probability, so
        // that is what both routes are measured against
        const long double truth =
          std::abs(rect_prob_reference(g, v, a1, b1, a2, b2));
        ASSERT_GT(truth, 0.0L);

        Eigen::MatrixXd atom(1, 4);
        atom << b1, b2, a1, a2;
        const double exact = dd.pdf(atom)(0) * w * w;

        Eigen::MatrixXd corners(4, 2);
        corners << b1, b2, a1, b2, b1, a2, a1, a2;
        const Eigen::VectorXd c = tll.cdf(corners);
        const double differenced = std::abs((c(0) + c(3)) - (c(1) + c(2)));

        worst_exact = std::max(
          worst_exact, std::abs(static_cast<double>((exact - truth) / truth)));
        worst_corners = std::max(
          worst_corners,
          std::abs(static_cast<double>((differenced - truth) / truth)));
      }
    }
    // one power of the atom width rather than two. The margin is an order of
    // magnitude and more on every width tested, but the fitted grid differs
    // between platforms, so the assertion is deliberately not on the ratio's
    // size
    EXPECT_GT(worst_corners, 3.0 * worst_exact)
      << "atom width 1/" << k << ": exact " << worst_exact << ", four-corner "
      << worst_corners;
    EXPECT_LT(worst_exact, 1e-9) << "atom width 1/" << k << ": " << worst_exact;
  }
}

TEST(test_bicop_kernel_golden, golden_fits)
{
  auto bc =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.5));
  const auto data = bc.simulate(500, false, { 5 });
  Eigen::MatrixXd probe(6, 2);
  // clang-format off
  probe << 0.1, 0.1,  0.25, 0.75,  0.5, 0.5,
           0.75, 0.25,  0.9, 0.9,  0.05, 0.95;
  // clang-format on

  struct GoldenCase
  {
    std::string method;
    double npars;
    double loglik;
    Eigen::VectorXd pdf, hfunc1, hinv1, cdf, grid_probes;
  };
  std::vector<GoldenCase> cases(3);
  cases[0].method = "constant";
  cases[0].npars = 33.646302178176597;
  cases[0].loglik = 81.051627643486043;
  cases[0].pdf = Eigen::VectorXd(6);
  cases[0].pdf << 1.8553769612696849, 0.71905394212001572, 1.1132331892502385,
    0.78054297920988647, 2.2138469095355662, 0.17841490199757945;
  cases[0].hfunc1 = Eigen::VectorXd(6);
  cases[0].hfunc1 << 0.21597110731726962, 0.87296582169248538,
    0.52241662276416134, 0.14050201701025292, 0.80018066794485276,
    0.99546832764556548;
  cases[0].hinv1 = Eigen::VectorXd(6);
  cases[0].hinv1 << 0.043211975341977862, 0.60662159169461649,
    0.47985820575725441, 0.38099515672202644, 0.94532982307914282,
    0.79422062172685381;
  cases[0].cdf = Eigen::VectorXd(6);
  cases[0].cdf << 0.025335030849993632, 0.22730443098769512, 0.3241025271408251,
    0.2301538967363421, 0.83085985696395981, 0.049794955901721526;
  cases[0].grid_probes = Eigen::VectorXd(5);
  cases[0].grid_probes << 19.071577221024612, 2.3967847867826735,
    1.1006336264863241, 2.8220613563674504, 0.00018751491907533226;

  cases[1].method = "linear";
  cases[1].npars = 35.338917876106457;
  cases[1].loglik = 80.353138795438497;
  cases[1].pdf = Eigen::VectorXd(6);
  cases[1].pdf << 1.8947710514368739, 0.70208886034128259, 1.1359923885290628,
    0.75668809206148624, 2.1899353595944291, 0.15706279174003093;
  cases[1].hfunc1 = Eigen::VectorXd(6);
  cases[1].hfunc1 << 0.21937464394253284, 0.88168682624462924,
    0.52067020533473329, 0.12823260084990906, 0.7946400487074099,
    0.99659521934291107;
  cases[1].hinv1 = Eigen::VectorXd(6);
  cases[1].hinv1 << 0.042910951969502037, 0.59318021314459446,
    0.48180103071066865, 0.39471031533234885, 0.94845460800460724,
    0.78715100116201819;
  cases[1].cdf = Eigen::VectorXd(6);
  cases[1].cdf << 0.026835056324227967, 0.22942567563579999,
    0.32996381701740618, 0.23227560978548162, 0.83275638602598656,
    0.049874025004597457;
  cases[1].grid_probes = Eigen::VectorXd(5);
  cases[1].grid_probes << 23.502804798341899, 2.4332732657519305,
    1.1242500986624777, 2.8331294024995208, 1.0815613829688912e-05;

  cases[2].method = "quadratic";
  cases[2].npars = 31.043428276102699;
  cases[2].loglik = 75.313384723775854;
  cases[2].pdf = Eigen::VectorXd(6);
  cases[2].pdf << 1.8241530235227985, 0.70680207401797246, 1.1448736334017708,
    0.74421014266803998, 2.1989237914909254, 0.12918557768250744;
  cases[2].hfunc1 = Eigen::VectorXd(6);
  cases[2].hfunc1 << 0.21435734837302323, 0.88555302119061574,
    0.52316485599743112, 0.12763224043316837, 0.77991937307500725,
    0.99725177193622017;
  cases[2].hinv1 = Eigen::VectorXd(6);
  cases[2].hinv1 << 0.043015071823776674, 0.58943613807336381,
    0.47977448787460736, 0.39604440567519045, 0.95393736254219763,
    0.77956850165947533;
  cases[2].cdf = Eigen::VectorXd(6);
  cases[2].cdf << 0.027458525857429944, 0.23024457089224548,
    0.33216333838264811, 0.23226222588736747, 0.83469076530775521,
    0.049897694250765887;
  cases[2].grid_probes = Eigen::VectorXd(5);
  cases[2].grid_probes << 42.17681571174333, 2.4328295131619182,
    1.1385564488216271, 3.1442067402924687, 4.1152602621228373e-08;

  for (const auto& gc : cases) {
    FitControlsBicop controls({ BicopFamily::tll });
    controls.set_nonparametric_method(gc.method);
    Bicop tll(BicopFamily::tll);
    tll.fit(data, controls);
    EXPECT_NEAR(tll.get_npars(), gc.npars, 1e-8) << gc.method;
    EXPECT_NEAR(tll.get_loglik(), gc.loglik, 1e-8) << gc.method;
    EXPECT_TRUE(all_close(tll.pdf(probe), gc.pdf, 1e-8, 1e-10)) << gc.method;
    EXPECT_TRUE(all_close(tll.hfunc1(probe), gc.hfunc1, 1e-8, 1e-10))
      << gc.method;
    EXPECT_TRUE(all_close(tll.hinv1(probe), gc.hinv1, 1e-8, 1e-8)) << gc.method;
    EXPECT_TRUE(all_close(tll.cdf(probe), gc.cdf, 1e-8, 1e-10)) << gc.method;
    const Eigen::MatrixXd grid = tll.get_parameters();
    Eigen::VectorXd gp(5);
    gp << grid(0), grid(217), grid(435), grid(653), grid(880);
    EXPECT_TRUE(all_close(gp, gc.grid_probes, 1e-8, 1e-10)) << gc.method;
  }
}

namespace {

class TllLocalLikelihood : public TllBicop
{
public:
  using TllBicop::fit_local_likelihood;
  using TllBicop::select_bandwidth;
  using TllBicop::set_var_types;
};

//! The local likelihood fit at `x` by Newton's method, with the integral of
//! the kernel computed by the trapezoid rule in the coordinates whitened by
//! the bandwidth. Returns the estimate and the influence
//! `W_B(0) / n * (M^{-1})_{00}`.
std::pair<double, double>
brute_force_local_likelihood(const Eigen::Vector2d& x,
                             const Eigen::MatrixXd& data,
                             const Eigen::Matrix2d& B,
                             const std::string& method,
                             const Eigen::VectorXd& weights)
{
  const Eigen::Index p =
    (method == "constant") ? 1 : ((method == "linear") ? 3 : 6);
  const auto basis = [p](const Eigen::Vector2d& v) {
    Eigen::VectorXd a(p);
    a(0) = 1.0;
    if (p > 1) {
      a(1) = v(0);
      a(2) = v(1);
    }
    if (p > 3) {
      a(3) = v(0) * v(0) / 2.0;
      a(4) = v(0) * v(1);
      a(5) = v(1) * v(1) / 2.0;
    }
    return a;
  };
  const double two_pi = 2.0 * 3.14159265358979323846;
  const double kernel0 = 1.0 / (two_pi * std::sqrt(B.determinant()));
  const Eigen::Matrix2d Bi = B.inverse();
  const auto n = static_cast<double>(data.rows());

  // the data side of the score: sum_i w_i W_B(Z_i - x) A(Z_i - x), with every
  // observation a normal distribution of covariance `eps * B`
  const double eps = std::sqrt(std::numeric_limits<double>::epsilon());
  Eigen::VectorXd blur = Eigen::VectorXd::Zero(p);
  if (p > 3) {
    blur.tail(3) << B(0, 0) / 2.0, B(0, 1), B(1, 1) / 2.0;
  }
  Eigen::VectorXd moments = Eigen::VectorXd::Zero(p);
  for (Eigen::Index i = 0; i < data.rows(); ++i) {
    const Eigen::Vector2d v = data.row(i).transpose() - x;
    const double w = (weights.size() > 0) ? weights(i) : 1.0;
    moments +=
      w * kernel0 * std::exp(-0.5 * v.dot(Bi * v)) * (basis(v) + eps * blur);
  }

  // int W_B(v) g(v) dv = E[g(L z)] with z ~ N(0, I) and B = L L'
  const Eigen::Matrix2d L = B.llt().matrixL();
  const double h = 0.1;
  const int half = 100;
  std::vector<Eigen::VectorXd> nodes;
  std::vector<double> node_weights;
  for (int i1 = -half; i1 <= half; ++i1) {
    for (int i2 = -half; i2 <= half; ++i2) {
      const Eigen::Vector2d z(h * i1, h * i2);
      nodes.push_back(basis(L * z));
      node_weights.push_back(h * h * std::exp(-0.5 * z.squaredNorm()) / two_pi);
    }
  }

  Eigen::VectorXd a = Eigen::VectorXd::Zero(p);
  a(0) = std::log(moments(0) / n);
  Eigen::MatrixXd M(p, p);
  for (int it = 0; it < 100; ++it) {
    Eigen::VectorXd score = moments;
    M.setZero();
    for (size_t q = 0; q < nodes.size(); ++q) {
      const double e = node_weights[q] * std::exp(a.dot(nodes[q]));
      score -= n * e * nodes[q];
      M += e * nodes[q] * nodes[q].transpose();
    }
    const Eigen::VectorXd step = (n * M).ldlt().solve(score);
    a += step;
    if (step.lpNorm<Eigen::Infinity>() < 1e-14) {
      break;
    }
  }
  return { std::exp(a(0)), kernel0 / n * M.inverse()(0, 0) };
}

// The closed forms of the local likelihood estimate and of its influence at
// one point, written from the formulas: kernel sums over the observations
// within `reach` bandwidths, in the coordinates whitened by the bandwidth.
std::pair<double, double>
closed_form_local_likelihood(
  const Eigen::Vector2d& x,
  const Eigen::MatrixXd& data,
  const Eigen::Matrix2d& B,
  const std::string& method,
  const Eigen::VectorXd& weights,
  double reach = std::numeric_limits<double>::infinity())
{
  const double two_pi = 2.0 * 3.14159265358979323846;
  const double kernel0 = 1.0 / (two_pi * std::sqrt(B.determinant()));
  const Eigen::Matrix2d L = B.llt().matrixL();
  const auto n = static_cast<double>(data.rows());

  // whitened differences and their kernel weights
  Eigen::MatrixXd v(data.rows(), 2);
  Eigen::VectorXd kernel(data.rows());
  Eigen::VectorXd w = Eigen::VectorXd::Ones(data.rows());
  if (weights.size() > 0) {
    w = weights;
  }
  for (Eigen::Index i = 0; i < data.rows(); ++i) {
    v(i, 0) = (data(i, 0) - x(0)) / L(0, 0);
    v(i, 1) = (data(i, 1) - x(1) - L(1, 0) * v(i, 0)) / L(1, 1);
    const double squared = v(i, 0) * v(i, 0) + v(i, 1) * v(i, 1);
    kernel(i) = (squared <= reach * reach) ? std::exp(-0.5 * squared) : 0.0;
  }
  const Eigen::VectorXd wk = w.cwiseProduct(kernel);
  const double f = kernel0 * wk.sum() / n;
  const Eigen::Vector2d mu = v.transpose() * wk / wk.sum();
  const double influence = kernel0 / (n * f) * (wk.sum() / kernel.sum());
  if (method == "constant") {
    return { f, influence };
  }
  if (method == "linear") {
    return { f * std::exp(-0.5 * mu.squaredNorm()),
             influence * (1.0 + mu.squaredNorm()) };
  }
  Eigen::MatrixXd centered = v;
  centered.rowwise() -= mu.transpose();
  Eigen::Matrix2d S =
    centered.transpose() * wk.asDiagonal() * centered / wk.sum();
  S.diagonal().array() += std::sqrt(std::numeric_limits<double>::epsilon());
  if (!(S(0, 0) > 0.0) || !(S.determinant() > 1e-8 * S(0, 0) * S(1, 1))) {
    // close to singular, or made indefinite by negative weights
    const double nan = std::numeric_limits<double>::quiet_NaN();
    return { nan, nan };
  }
  const double t = mu.dot(S.inverse() * mu);
  return { f * std::exp(-0.5 * t) / std::sqrt(S.determinant()),
           influence * (2.0 + 0.5 * t * t) };
}

} // namespace

// Observations within ten bandwidths of a node enter its sums, and those
// further away can. At every node the kernel density estimate has to lie
// between the two closed forms, and wherever the far observations do not
// matter, the fit has to be the closed form with all of them.
TEST(test_bicop_kernel, local_likelihood_has_the_sums_of_the_closed_form)
{
  auto bc =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.8));
  const Eigen::MatrixXd sample =
    tools_stats::qnorm(bc.simulate(150, false, { 3 }));
  const Eigen::VectorXd uniform =
    tools_stats::simulate_uniform(150, 1, false, { 4 });
  const Eigen::VectorXd positive = 0.5 + uniform.array();
  const Eigen::VectorXd mixed = uniform.array() - 0.1;
  const Eigen::VectorXd nodes = Eigen::VectorXd::LinSpaced(20, -3.25, 3.25);
  const Eigen::Index m = nodes.size();
  // below this the closed forms lose digits to underflow
  const double tiny = 1e-250;

  // the closed forms at all pairs of nodes
  const auto closed_forms = [&](const Eigen::MatrixXd& data,
                                const Eigen::Matrix2d& B,
                                const std::string& method,
                                const Eigen::VectorXd& w,
                                double reach) {
    Eigen::ArrayX2d out(m * m, 2);
    for (Eigen::Index k = 0; k < m * m; ++k) {
      const Eigen::Vector2d x(nodes(k / m), nodes(k % m));
      std::tie(out(k, 0), out(k, 1)) =
        closed_form_local_likelihood(x, data, B, method, w, reach);
    }
    return out;
  };

  TllLocalLikelihood tll;
  for (double rho : { 0.8, -0.95 }) {
    Eigen::MatrixXd data = sample;
    data.col(1) *= (rho > 0.0) ? 1.0 : -1.0;
    // from a kernel that spans the grid to one that falls by `exp(-400)` from
    // a node to the next
    for (double scale : { 0.5, 0.05, 0.005, 0.0003 }) {
      Eigen::Matrix2d B;
      B << scale, scale * rho, scale * rho, scale;
      for (const auto& w : { Eigen::VectorXd(), positive, mixed }) {
        const bool negative = (w.size() > 0) && (w.minCoeff() < 0.0);
        const double infinite = std::numeric_limits<double>::infinity();
        const Eigen::ArrayXd density =
          closed_forms(data, B, "constant", w, infinite).col(0);
        const Eigen::ArrayXd close =
          closed_forms(data, B, "constant", w, 10.0).col(0);
        const double peak = density.maxCoeff();
        for (const std::string method : { "constant", "linear", "quadratic" }) {
          const Eigen::MatrixXd fit =
            tll.fit_local_likelihood(nodes, data, B, method, w);
          const Eigen::ArrayX2d full =
            closed_forms(data, B, method, w, infinite);
          Eigen::Index compared = 0;
          Eigen::Index faint = 0;
          for (Eigen::Index k = 0; k < m * m; ++k) {
            const std::string where = method + ", node " + std::to_string(k) +
                                      ", scale " + std::to_string(scale) +
                                      ", correlation " + std::to_string(rho);
            EXPECT_TRUE((std::isfinite)(fit(k, 0))) << where;
            EXPECT_GE(fit(k, 0), 0.0) << where;
            if (method == "constant" && !negative) {
              EXPECT_GE(fit(k, 0), close(k) * (1.0 - 1e-9) - tiny) << where;
              EXPECT_LE(fit(k, 0), density(k) * (1.0 + 1e-9) + tiny) << where;
            }
            // the quadratic fit is only well conditioned where it has mass,
            // and sums of mixed signs only where they do not cancel
            const bool has_mass =
              (density(k) > 1e-6 * peak) &&
              ((method == "constant") || (full(k, 0) > 1e-6 * peak));
            const bool complete = (full(k, 0) > tiny) && !negative &&
                                  (close(k) >= density(k) * (1.0 - 1e-12));
            if (!has_mass && !(complete && (method != "quadratic"))) {
              continue;
            }
            ++compared;
            faint += !has_mass;
            EXPECT_NEAR(fit(k, 0) / full(k, 0), 1.0, 1e-9)
              << where << ", " << fit(k, 0) << " vs " << full(k, 0);
            EXPECT_NEAR(fit(k, 1) / full(k, 1), 1.0, 1e-9) << where;
          }
          // every kind of node occurs, or the test checks nothing
          if (scale > 0.01) {
            EXPECT_GT(compared, 20) << method << ", scale " << scale;
          }
          if (scale == 0.05 && !negative && method != "quadratic") {
            EXPECT_GT(faint, 5) << method << ", correlation " << rho;
          }
        }
      }
    }
  }
}

// The sums run over the observations in batches. With a kernel that spans the
// grid, every observation matters at every node, whichever batch it is in.
TEST(test_bicop_kernel, local_likelihood_sums_all_batches)
{
  auto bc =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.9));
  const Eigen::MatrixXd data =
    tools_stats::qnorm(bc.simulate(2500, false, { 3 }));
  const Eigen::VectorXd weights =
    0.5 + tools_stats::simulate_uniform(2500, 1, false, { 4 }).array();
  const Eigen::Matrix2d B = 4.0 * Eigen::Matrix2d::Identity();
  const Eigen::VectorXd nodes = Eigen::VectorXd::LinSpaced(8, -3.25, 3.25);
  const Eigen::Index m = nodes.size();

  TllLocalLikelihood tll;
  for (const std::string method : { "constant", "linear", "quadratic" }) {
    for (const auto& w : { Eigen::VectorXd(), weights }) {
      const Eigen::MatrixXd fit =
        tll.fit_local_likelihood(nodes, data, B, method, w);
      for (Eigen::Index k = 0; k < m * m; ++k) {
        const Eigen::Vector2d x(nodes(k / m), nodes(k % m));
        const auto [estimate, influence] =
          closed_form_local_likelihood(x, data, B, method, w);
        EXPECT_NEAR(fit(k, 0) / estimate, 1.0, 1e-10) << method << " " << k;
        EXPECT_NEAR(fit(k, 1) / influence, 1.0, 1e-10) << method << " " << k;
      }
    }
  }
}

TEST(test_bicop_kernel, local_likelihood_needs_equally_spaced_nodes)
{
  const Eigen::MatrixXd data =
    tools_stats::qnorm(tools_stats::simulate_uniform(50, 2, false, { 3 }));
  const Eigen::Matrix2d B = 0.1 * Eigen::Matrix2d::Identity();
  Eigen::VectorXd nodes = Eigen::VectorXd::LinSpaced(10, -3.0, 3.0);

  TllLocalLikelihood tll;
  EXPECT_NO_THROW(
    tll.fit_local_likelihood(nodes, data, B, "constant", Eigen::VectorXd()));
  nodes(4) += 0.01;
  EXPECT_ANY_THROW(
    tll.fit_local_likelihood(nodes, data, B, "constant", Eigen::VectorXd()));
  EXPECT_ANY_THROW(tll.fit_local_likelihood(
    nodes.reverse(), data, B, "constant", Eigen::VectorXd()));
}

// One observation, or one with all the weight, says nothing about the
// dependence. The fit is independence then, and has mass in every sample.
TEST(test_bicop_kernel, fits_to_few_observations_have_mass)
{
  const Eigen::MatrixXd center = Eigen::MatrixXd::Constant(1, 2, 0.5);
  for (int n : { 1, 2, 3, 5, 8 }) {
    const Eigen::MatrixXd u = tools_stats::simulate_uniform(n, 2, false, { 3 });
    Eigen::MatrixXd discrete(n, 4);
    discrete << (4.0 * u).array().ceil() / 4.0, (4.0 * u).array().floor() / 4.0;
    Eigen::VectorXd one = Eigen::VectorXd::Zero(n);
    one(n / 2) = 1.0;

    for (const std::string method : { "constant", "linear", "quadratic" }) {
      for (const std::string type : { "c", "d" }) {
        for (const auto& weights : { Eigen::VectorXd(), one }) {
          SCOPED_TRACE(testing::Message()
                       << method << ", " << type << ", " << n
                       << " observations, " << weights.size() << " weights");
          FitControlsBicop controls({ BicopFamily::tll });
          controls.set_nonparametric_method(method);
          controls.set_weights(weights);
          Bicop tll(BicopFamily::tll);
          tll.set_var_types({ type, type });
          tll.fit((type == "c") ? u : discrete, controls);
          EXPECT_TRUE((std::isfinite)(tll.get_npars()));
          EXPECT_TRUE((std::isfinite)(tll.get_loglik()));
          EXPECT_TRUE((std::isfinite)(tll.get_tau()));

          tll.set_var_types({ "c", "c" });
          const bool single = (n == 1) || (weights.size() > 0);
          EXPECT_NEAR(tll.hfunc1(center)(0), 0.5, single ? 0.01 : 0.49);
        }
      }
    }
  }
}

// Rows with a missing value or weight are dropped, and an infinite weight or a
// sum of zero leaves none.
TEST(test_bicop_kernel, fit_without_observations_is_an_error)
{
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(20, 2, false, { 3 });
  Eigen::MatrixXd discrete(20, 4);
  discrete << (4.0 * u).array().ceil() / 4.0, (4.0 * u).array().floor() / 4.0;
  Eigen::VectorXd infinite = Eigen::VectorXd::Ones(20);
  infinite(4) = std::numeric_limits<double>::infinity();
  FitControlsBicop controls({ BicopFamily::tll });
  for (const std::string type : { "c", "d" }) {
    Bicop tll(BicopFamily::tll);
    tll.set_var_types({ type, type });
    Eigen::MatrixXd data = (type == "c") ? u : discrete;
    for (const auto& weights : { Eigen::VectorXd::Zero(20).eval(), infinite }) {
      const auto fit = [&] {
        controls.set_weights(weights);
        tll.fit(data, controls);
      };
      EXPECT_THROW(fit(), std::runtime_error) << type;
    }
    controls.set_weights(Eigen::VectorXd());
    data.setConstant(std::numeric_limits<double>::quiet_NaN());
    EXPECT_THROW(tll.fit(data, controls), std::runtime_error) << type;
  }
}

// With `K_i` the kernel at observation `i`, scaled to one at zero, the
// influence of the constant fit is `1 / sum_i K_i`. The quadratic fit has six
// coefficients where the constant one has one, and its influence is larger.
TEST(test_bicop_kernel, quadratic_influence_is_at_least_the_constant_one)
{
  // strong dependence and a narrow bandwidth: most nodes have few
  // observations near them
  auto bc =
    Bicop(BicopFamily::clayton, 90, Eigen::MatrixXd::Constant(1, 1, 8.0));
  const Eigen::MatrixXd data = tools_stats::qnorm(
    tools_stats::to_pseudo_obs(bc.simulate(1000, false, { 7 })));
  Eigen::Matrix2d B;
  B << 0.09, -0.083, -0.083, 0.09;
  const Eigen::VectorXd nodes = Eigen::VectorXd::LinSpaced(30, -3.25, 3.25);

  TllLocalLikelihood tll;
  const Eigen::MatrixXd constant =
    tll.fit_local_likelihood(nodes, data, B, "constant", Eigen::VectorXd());
  const Eigen::MatrixXd quadratic =
    tll.fit_local_likelihood(nodes, data, B, "quadratic", Eigen::VectorXd());
  size_t finite = 0;
  size_t sparse = 0;
  for (Eigen::Index k = 0; k < quadratic.rows(); ++k) {
    EXPECT_GE(quadratic(k, 1), constant(k, 1) * (1.0 - 1e-12)) << "node " << k;
    finite += (std::isfinite)(quadratic(k, 1));
    sparse += (constant(k, 1) > 1e6);
  }
  EXPECT_GT(finite, 100u);
  EXPECT_GT(sparse, 100u);
}

// Observations close to a line have a local covariance with a small
// determinant, and it still tells the influence.
TEST(test_bicop_kernel, quadratic_influence_is_accurate_close_to_a_line)
{
  const Eigen::MatrixXd z =
    tools_stats::qnorm(tools_stats::simulate_uniform(300, 2, false, { 6 }));
  Eigen::Matrix2d B;
  B << 0.3, 0.18, 0.18, 0.3;
  const Eigen::VectorXd nodes = Eigen::VectorXd::LinSpaced(7, -1.5, 1.5);
  const Eigen::Index m = nodes.size();

  TllLocalLikelihood tll;
  for (double distance : { 1e-2, 1e-3 }) {
    Eigen::MatrixXd data = z;
    data.col(1) = 0.8 * z.col(0) + distance * z.col(1);
    const Eigen::MatrixXd fit =
      tll.fit_local_likelihood(nodes, data, B, "quadratic", Eigen::VectorXd());
    for (Eigen::Index k = 0; k < m * m; ++k) {
      const Eigen::Vector2d x(nodes(k / m), nodes(k % m));
      const double influence =
        closed_form_local_likelihood(x, data, B, "quadratic", Eigen::VectorXd())
          .second;
      EXPECT_NEAR(fit(k, 1) / influence, 1.0, 1e-6)
        << "distance " << distance << ", node " << k;
    }
  }
}

TEST(test_bicop_kernel, local_likelihood_maximizes_the_local_likelihood)
{
  // a correlated bandwidth, on the normal scale
  auto bc =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.6));
  const Eigen::MatrixXd data =
    tools_stats::qnorm(bc.simulate(200, false, { 3 }));
  Eigen::Matrix2d B;
  B << 0.3, 0.18, 0.18, 0.3;
  const Eigen::VectorXd nodes = Eigen::VectorXd::LinSpaced(7, -1.5, 1.5);
  const Eigen::Index m = nodes.size();
  // pairs of nodes, by their indices
  Eigen::Matrix<Eigen::Index, 4, 2> pairs;
  pairs << 4, 2, 3, 3, 6, 5, 1, 5;
  const Eigen::VectorXd weights =
    1.0 + tools_stats::simulate_uniform(200, 1, false, { 4 }).array();

  TllLocalLikelihood tll;
  for (const std::string method : { "constant", "linear", "quadratic" }) {
    const Eigen::MatrixXd fit =
      tll.fit_local_likelihood(nodes, data, B, method, Eigen::VectorXd());
    const Eigen::MatrixXd weighted =
      tll.fit_local_likelihood(nodes, data, B, method, weights);
    ASSERT_EQ(fit.rows(), m * m);
    for (Eigen::Index p = 0; p < pairs.rows(); ++p) {
      const Eigen::Index k = pairs(p, 0) * m + pairs(p, 1);
      const Eigen::Vector2d x(nodes(pairs(p, 0)), nodes(pairs(p, 1)));
      const auto [estimate, influence] =
        brute_force_local_likelihood(x, data, B, method, Eigen::VectorXd());
      EXPECT_NEAR(fit(k, 0) / estimate, 1.0, 1e-9) << method << " " << p;
      EXPECT_NEAR(fit(k, 1) / influence, 1.0, 1e-9) << method << " " << p;
      const double weighted_estimate =
        brute_force_local_likelihood(x, data, B, method, weights).first;
      EXPECT_NEAR(weighted(k, 0) / weighted_estimate, 1.0, 1e-9)
        << method << " " << p;
    }
  }
}

// Dependence without a trend: a correlation of zero is as good as any.
TEST(test_bicop_kernel, fits_an_uncorrelated_sample)
{
  for (const Eigen::Index n : { 8, 100, 1000 }) {
    // looks the same after a quarter turn, so its correlation is zero
    Eigen::MatrixXd u(n, 2);
    for (Eigen::Index i = 0; i < n / 2; i += 2) {
      const Eigen::Index turn[] = { i, i + 1, n - 1 - i, n - 2 - i };
      for (int k = 0; k < 4; ++k) {
        u.row(turn[k]) << static_cast<double>(turn[k] + 1),
          static_cast<double>(turn[(k + 1) % 4] + 1);
      }
    }
    u /= static_cast<double>(n + 1);
    Eigen::VectorXd weights = Eigen::VectorXd::Ones(n);
    weights(0) += 1e-9;

    for (const std::string method : { "constant", "linear", "quadratic" }) {
      const std::string label = method + ", n = " + std::to_string(n);
      FitControlsBicop controls({ BicopFamily::tll });
      controls.set_nonparametric_method(method);
      Bicop tll(BicopFamily::tll);
      tll.fit(u, controls);
      ASSERT_TRUE(tll.get_parameters().allFinite()) << label;

      controls.set_weights(weights);
      Bicop almost(BicopFamily::tll);
      almost.fit(u, controls);
      EXPECT_TRUE(
        all_close(almost.get_parameters(), tll.get_parameters(), 1e-6, 1e-6))
        << label;
    }
  }
}

namespace {

double
effective_size(const Eigen::VectorXd& weights)
{
  return std::pow(weights.sum(), 2) / weights.squaredNorm();
}

//! What the bandwidth rule multiplies the variances of a constant fit by, next
//! to the power of the effective sample size, for the normal scores `z` of
//! `observations`.
double
bandwidth_factor(const Eigen::MatrixXd& z,
                 const Eigen::MatrixXd& observations,
                 const Eigen::VectorXd& weights = Eigen::VectorXd(),
                 const std::vector<std::string>& var_types = { "c", "c" },
                 const std::vector<size_t>& order = {})
{
  TllLocalLikelihood tll;
  tll.set_var_types(var_types);
  const Eigen::Matrix2d B =
    tll.select_bandwidth(z, "constant", weights, observations, order);
  EXPECT_NEAR(B(0, 0), B(1, 1), 1e-15);
  return B(0, 0) * std::cbrt((weights.size() > 0)
                               ? effective_size(weights)
                               : static_cast<double>(z.rows()));
}

} // namespace

// The largest bandwidth is that of a Gaussian density, and the more a density
// is curved, the smaller the bandwidth gets.
TEST(test_bicop_kernel, bandwidth_follows_the_curvature)
{
  const size_t n = 2000;
  const Eigen::VectorXd weights = Eigen::VectorXd::Constant(n, 1.0 / n);
  Eigen::MatrixXd x = tools_stats::simulate_uniform(n, 2, false, { 7 });
  const Eigen::ArrayXd noise = tools_stats::qnorm(x).col(1).array();
  const auto factor = [&] {
    const Eigen::MatrixXd u = tools_stats::to_pseudo_obs(x);
    const Eigen::MatrixXd z = tools_stats::qnorm(u);
    const double curvature = tools_stats::relative_curvature(
      z, wdm::wdm(z, "cor")(0, 1), weights, 1.0 / n);
    const double res = bandwidth_factor(z, u);
    EXPECT_NEAR(
      res, 1.15 * std::pow(std::max(1.0, curvature), -1.0 / 3.0), 1e-12);
    return res;
  };
  EXPECT_NEAR(factor(), 1.15, 0.05); // independence

  double previous = 1.15;
  for (double sd : { 0.1, 0.03, 0.01 }) { // parabolas
    x.col(1) = (x.col(0).array() - 0.5).square() + sd * noise;
    const double current = factor();
    EXPECT_LT(current, 0.8 * previous) << "sd = " << sd;
    previous = current;
  }
}

// Rows that repeat each other are one draw with their total weight. Taken for
// several, they would look like clusters.
TEST(test_bicop_kernel, repeated_rows_do_not_collapse_the_bandwidth)
{
  const Eigen::Index n = 300;
  const Eigen::MatrixXd u =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.5))
      .simulate(static_cast<size_t>(n), false, { 3 });
  const Eigen::MatrixXd z = tools_stats::qnorm(u);

  // the weights of a bootstrap sample, and rows as often as these say
  Eigen::VectorXd counts(n);
  for (Eigen::Index i = 0; i < n; ++i) {
    counts(i) = static_cast<double>((i * i) % 5);
  }
  Eigen::MatrixXd u_repeated(static_cast<Eigen::Index>(counts.sum()), 2);
  for (Eigen::Index i = 0, row = 0; i < n; ++i) {
    for (int copy = 0; copy < counts(i); ++copy) {
      u_repeated.row(row++) = u.row(i);
    }
  }
  const Eigen::MatrixXd z_repeated = tools_stats::qnorm(u_repeated);
  const double weighted = bandwidth_factor(z, u, counts);
  EXPECT_NEAR(bandwidth_factor(z_repeated, u_repeated), weighted, 1e-12);
  EXPECT_GT(weighted, 0.9);
  // they also are one draw next to a discrete variable, but if both variables
  // are discrete, ties are natural
  EXPECT_NEAR(bandwidth_factor(z_repeated, u_repeated, {}, { "d", "c" }),
              weighted,
              1e-12);
  EXPECT_LT(bandwidth_factor(z_repeated, u_repeated, {}, { "d", "d" }),
            0.5 * weighted);

  // a fit breaks ties, but looks for copies in the values as recorded
  FitControlsBicop controls({ BicopFamily::tll });
  controls.set_weights(counts);
  controls.set_nonparametric_mult(
    std::cbrt(effective_size(counts) / counts.sum()));
  Bicop fit_weighted(BicopFamily::tll);
  fit_weighted.fit(u, controls);
  Bicop fit_repeated(BicopFamily::tll);
  fit_repeated.fit(u_repeated);
  const Eigen::MatrixXd probe =
    tools_stats::simulate_uniform(1000, 2, false, { 1 });
  const Eigen::VectorXd diff =
    fit_repeated.pdf(probe) - fit_weighted.pdf(probe);
  EXPECT_LT(diff.cwiseAbs().mean(), 0.05);

  // one row that makes up a twentieth of the sample
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(n);
  weights(5) = static_cast<double>(n) / 19.0;
  EXPECT_GT(bandwidth_factor(z, u, weights), 1.0);
}

// Copies that move apart become draws of their own, and not at once.
TEST(test_bicop_kernel, bandwidth_is_continuous_in_near_ties)
{
  const Eigen::Index n = 200;
  const Eigen::MatrixXd half =
    Bicop(BicopFamily::clayton, 0, Eigen::MatrixXd::Constant(1, 1, 3.0))
      .simulate(static_cast<size_t>(n / 2), false, { 4 });
  Eigen::MatrixXd u(n, 2);
  u << half, half;
  const Eigen::MatrixXd z = tools_stats::qnorm(u);
  const auto factor = [&](double distance) {
    Eigen::MatrixXd apart = u;
    apart.bottomRows(n / 2).array() += distance;
    return bandwidth_factor(z, apart);
  };

  // where the bandwidth changes most, down to a tiny change of the distance
  double near = 0.0;
  double far = 10.0 * tools_stats::default_soft_scale();
  EXPECT_NEAR(factor(far), factor(1e-3), 1e-12);
  EXPECT_GT(factor(near), 2.0 * factor(far));
  for (int k = 0; k < 16; ++k) {
    const double middle = 0.5 * (near + far);
    const double at_middle = factor(middle);
    EXPECT_LE(at_middle, factor(near) + 1e-12);
    EXPECT_GE(at_middle, factor(far) - 1e-12);
    if (factor(near) - at_middle > at_middle - factor(far)) {
      far = middle;
    } else {
      near = middle;
    }
  }
  EXPECT_LT(factor(near) - factor(far), 0.02);
}

// A known order of the first variable only saves time, and may be a wrong one.
TEST(test_bicop_kernel, bandwidth_does_not_depend_on_the_known_order)
{
  const Eigen::Index n = 500;
  const Eigen::MatrixXd raw =
    tools_stats::simulate_uniform(static_cast<size_t>(n), 2, false, { 6 });
  Eigen::MatrixXd tied = raw;
  tied.col(0) = (20.0 * raw.col(0)).array().ceil() / 21.0;
  Eigen::MatrixXd close = raw;
  close.bottomRows(n / 2) = raw.topRows(n / 2).array() + 1e-8;
  Eigen::MatrixXd copied = raw;
  copied.bottomRows(n / 2) = raw.topRows(n / 2);
  for (const auto& u : { raw, tied, close, copied }) {
    const Eigen::MatrixXd psobs = tools_stats::pair_soft_pseudo_obs(u, {}, 0.0);
    const Eigen::MatrixXd z = tools_stats::qnorm(psobs);
    const auto order = tools_stats::order_from_ranks(psobs.col(0));
    ASSERT_EQ(static_cast<Eigen::Index>(order.size()), n);
    const double factor = bandwidth_factor(z, u);
    EXPECT_EQ(bandwidth_factor(z, u, {}, { "c", "c" }, order), factor);
    EXPECT_EQ(bandwidth_factor(
                z, u, {}, { "c", "c" }, { order.rbegin(), order.rend() }),
              factor);
  }
}

// Weights leave fewer effective observations than there are rows.
TEST(test_bicop_kernel, bandwidth_uses_the_effective_sample_size)
{
  const Eigen::Index n = 400;
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(n, 2, false, { 4 });
  const Eigen::MatrixXd z = tools_stats::qnorm(u);
  const auto variance = [&](const std::string& method,
                            const Eigen::VectorXd& weights,
                            Eigen::Index rows) {
    return TllLocalLikelihood().select_bandwidth(
      z.topRows(rows), method, weights, u.topRows(rows))(0, 0);
  };

  // rows with weight zero are no observations
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(n);
  weights.tail(n / 2).setZero();
  for (const std::string method : { "constant", "linear", "quadratic" }) {
    const double without = variance(method, {}, n / 2);
    EXPECT_NEAR(variance(method, weights, n), without, 1e-12) << method;
  }

  // the data are independent, and both curvatures below that of a Gaussian
  weights = Eigen::VectorXd::LinSpaced(n, 0.0, 1.0).array().pow(3);
  const double ratio = static_cast<double>(n) / effective_size(weights);
  ASSERT_GT(ratio, 2.0);
  const std::map<std::string, double> powers = { { "constant", 1.0 / 3.0 },
                                                 { "linear", 1.0 / 3.0 },
                                                 { "quadratic", 0.2 } };
  for (const auto& power : powers) {
    EXPECT_NEAR(variance(power.first, weights, n) /
                  variance(power.first, {}, n),
                std::pow(ratio, power.second),
                1e-12)
      << power.first;
  }
}

TEST(test_bicop_kernel, bandwidth_of_small_samples_is_positive)
{
  for (int n = 2; n <= 12; ++n) {
    for (int seed = 1; seed <= 10; ++seed) {
      const Eigen::MatrixXd raw =
        tools_stats::simulate_uniform(n, 2, false, { seed });
      const Eigen::VectorXd weights =
        tools_stats::simulate_uniform(n, 1, false, { seed, 1 });
      for (double levels : { 1.0, 2.0, 5.0, 1e9 }) { // the fewer, the more ties
        const Eigen::MatrixXd u = (levels * raw).array().ceil() / (levels + 1);
        for (const auto& w : { Eigen::VectorXd(), weights }) {
          const Eigen::MatrixXd z =
            tools_stats::qnorm(tools_stats::pair_soft_pseudo_obs(u, w, 0.0));
          for (const std::string type : { "c", "d" }) {
            const double factor = bandwidth_factor(z, u, w, { type, type });
            EXPECT_GT(factor, 0.0) << n << ", " << seed << ", " << levels;
            EXPECT_LE(factor, 1.15 + 1e-12)
              << n << ", " << seed << ", " << levels;
          }
        }
      }
    }
  }
}

// The weights are standardized over all rows, and rows can be dropped after
// that. Those left then have a total weight that says nothing.
TEST(test_bicop_kernel, weights_of_dropped_rows_do_not_matter)
{
  const Bicop cop(
    BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.8));
  const Eigen::MatrixXd u = cop.simulate(200, false, { 3 });
  Eigen::MatrixXd incomplete = u;
  incomplete.col(0).tail(100).setConstant(
    std::numeric_limits<double>::quiet_NaN());

  for (const std::string method : { "constant", "linear", "quadratic" }) {
    FitControlsBicop controls({ BicopFamily::tll });
    controls.set_nonparametric_method(method);
    Eigen::VectorXd weights = Eigen::VectorXd::LinSpaced(200, 0.5, 2.0);
    controls.set_weights(weights.head(100));
    Bicop complete(BicopFamily::tll);
    complete.fit(u.topRows(100), controls);
    for (double weight : { 0.0, 1.0, 1e4, 1e8, 1e12 }) {
      weights.tail(100).setConstant(weight);
      controls.set_weights(weights);
      Bicop fitted(BicopFamily::tll);
      fitted.fit(incomplete, controls);
      Bicop selected;
      selected.select(incomplete, controls);
      for (const Bicop& tll : { fitted, selected }) {
        const std::string label = method + ", " + std::to_string(weight);
        EXPECT_TRUE(all_close(
          tll.get_parameters(), complete.get_parameters(), 1e-10, 1e-10))
          << label;
        EXPECT_NEAR(tll.get_npars(), complete.get_npars(), 1e-9) << label;
        EXPECT_NEAR(tll.get_loglik(), complete.get_loglik(), 1e-9) << label;
      }
    }
  }
}

TEST(test_bicop_kernel_golden, hfunc_hinv_identity)
{
  auto bc =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.5));
  const auto data = bc.simulate(500, false, { 5 });

  for (const auto& method : { std::string("constant"),
                              std::string("linear"),
                              std::string("quadratic") }) {
    FitControlsBicop controls({ BicopFamily::tll });
    controls.set_nonparametric_method(method);
    Bicop tll(BicopFamily::tll);
    tll.fit(data, controls);

    // round trip on a deterministic interior grid
    Eigen::MatrixXd u(9 * 9, 2);
    Eigen::VectorXd g = Eigen::VectorXd::LinSpaced(9, 0.1, 0.9);
    size_t k = 0;
    for (long i = 0; i < 9; ++i) {
      for (long j = 0; j < 9; ++j) {
        u(k, 0) = g(i);
        u(k, 1) = g(j);
        ++k;
      }
    }
    Eigen::MatrixXd u_inv = u;
    u_inv.col(1) = tll.hinv1(u);
    Eigen::VectorXd q = tll.hfunc1(u_inv);
    EXPECT_TRUE(all_close(q, u.col(1), 0.0, 1e-8)) << method;

    // monotonicity of hinv1 in the target quantile
    Eigen::MatrixXd u_mono(50, 2);
    u_mono.col(0) = Eigen::VectorXd::Constant(50, 0.4);
    u_mono.col(1) = Eigen::VectorXd::LinSpaced(50, 0.01, 0.99);
    Eigen::VectorXd v = tll.hinv1(u_mono);
    for (long i = 1; i < v.size(); ++i) {
      EXPECT_GE(v(i), v(i - 1) - 1e-12) << method;
    }
  }
}
}

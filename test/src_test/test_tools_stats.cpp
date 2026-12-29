// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "include/test_utils.hpp"
#include "include/tll_test.hpp"
#include <algorithm>
#include <limits>
#include <vector>

namespace test_tools_stats {

using namespace test_tll;
using test_utils::all_close;

TEST(test_tools_stats, to_pseudo_obs_is_correct)
{

  int n = 9;

  // X1 = (1,...,n) and X2 = (n, ..., 1)
  // X = (X1, X2)
  Eigen::MatrixXd X(n, 2);
  X.col(0) = Eigen::VectorXd::LinSpaced(n, 1, n);
  X.col(1) = Eigen::VectorXd::LinSpaced(n, n, 1);

  // U = pobs(X)
  Eigen::MatrixXd U = tools_stats::to_pseudo_obs(X);
  for (int i = 0; i < 9; i++) {
    EXPECT_NEAR(U(i, 0), (i + 1.0) * 0.1, 1e-2);
    EXPECT_NEAR(U(i, 1), 1.0 - (i + 1.0) * 0.1, 1e-2);
  }

  Eigen::MatrixXd X2 = tools_stats::simulate_uniform(100, 2, false, { 1 });
  EXPECT_NO_THROW(tools_stats::to_pseudo_obs(X2, "random"));
  EXPECT_NO_THROW(tools_stats::to_pseudo_obs(X2, "first"));
  EXPECT_ANY_THROW(tools_stats::to_pseudo_obs(X2, "something"));

  auto weights = Eigen::VectorXd::Constant(100, 1.0);
  auto r1 = tools_stats::to_pseudo_obs(X2, "average");
  auto r2 = tools_stats::to_pseudo_obs(X2, "average", weights);
  EXPECT_TRUE(r1 == r2);

  r1 = tools_stats::to_pseudo_obs(X2, "first");
  r2 = tools_stats::to_pseudo_obs(X2, "first", weights);
  EXPECT_TRUE(r1 == r2);

  X2.col(0).head(50) = Eigen::VectorXd::Constant(50, NAN);
  auto u = tools_stats::to_pseudo_obs(X2);
  EXPECT_TRUE(std::isnan(u(0, 0)));
  EXPECT_GE(u.col(0).tail(50).maxCoeff(), 0.98);
}

TEST(test_tools_stats, qrng_are_correct)
{

  size_t d = 2;
  size_t n = 10;
  size_t N = 1000;
  double Nd = static_cast<double>(N);

  // seeded so the simulated evaluation points (and hence the test) are
  // deterministic across runs and platforms
  std::vector<int> seeds = { 1, 2, 3, 4, 5 };
  auto cop = Bicop(BicopFamily::gaussian);
  auto u = cop.simulate(n, false, seeds);
  auto U = tools_stats::ghalton(N, d);
  auto U1 = tools_stats::sobol(N, d);

  // Monte-Carlo CDF estimate at each simulated point using each low-discrepancy
  // sequence: p(i) = (1/N) sum_j 1{U_j1 <= u_i1, hinv1(U_j) <= u_i2}. ghalton
  // and sobol converge much faster than plain Monte Carlo, so at N = 1000 they
  // recover the analytical copula CDF to well within 1e-2.
  Eigen::VectorXd x(N), p(n), p1(n);
  for (size_t i = 0; i < n; i++) {
    auto f = [i, u](const double& u1, const double& u2) {
      return (u1 <= u(i, 0) && u2 <= u(i, 1)) ? 1.0 : 0.0;
    };
    x = U.col(0).binaryExpr(cop.hinv1(U), f);
    p(i) = x.sum() / Nd;
    x = U1.col(0).binaryExpr(cop.hinv1(U1), f);
    p1(i) = x.sum() / Nd;
  }

  x = cop.cdf(u);
  ASSERT_TRUE(all_close(p, x, 1e-2, 1e-2));  // ghalton
  ASSERT_TRUE(all_close(p1, x, 1e-2, 1e-2)); // sobol
}

namespace {

//! The matrix of a ridge regression on five cosines of the ranks of `x`, with
//! a penalty of `0.001 k^4`, for weights that sum to one.
Eigen::MatrixXd
cosine_smoother(const Eigen::VectorXd& x, const Eigen::VectorXd& w)
{
  const Eigen::Index n = x.size();
  Eigen::MatrixXd cosines(n, 5);
  for (Eigen::Index i = 0; i < n; ++i) {
    const double rank = (x.array() < x(i)).select(w, 0.0).sum() +
                        0.5 * (x.array() == x(i)).select(w, 0.0).sum();
    for (int k = 0; k < 5; ++k) {
      cosines(i, k) = std::cos((k + 1) * 3.141592653589793 * rank);
    }
  }
  cosines.rowwise() -= (w.transpose() * cosines).eval();
  Eigen::MatrixXd cov = cosines.transpose() * w.asDiagonal() * cosines;
  for (int k = 0; k < 5; ++k) {
    cov(k, k) += 0.001 * std::pow(k + 1, 4);
  }
  return cosines * cov.ldlt().solve(cosines.transpose() * w.asDiagonal());
}

} // namespace

// The squared maximal correlation is what regressing back and forth multiplies
// the best transform by.
TEST(test_tools_stats, mcor_is_the_limit_of_alternating_regressions)
{
  const Eigen::MatrixXd x = sample(BicopFamily::clayton, 1.5, 80, 9);
  const Eigen::VectorXd weights =
    0.2 + tools_stats::simulate_uniform(80, 1, false, { 4 }).array();
  for (const Eigen::MatrixXd& data : { x, discretize(x, 6, 6) }) {
    for (const auto& w : { Eigen::VectorXd::Ones(80).eval(), weights }) {
      const Eigen::VectorXd share = w / w.sum();
      const Eigen::MatrixXd round = cosine_smoother(data.col(0), share) *
                                    cosine_smoother(data.col(1), share);
      Eigen::VectorXd phi = data.col(0);
      for (int i = 0; i < 200; ++i) {
        phi = round * phi.normalized();
      }
      EXPECT_NEAR(tools_stats::pairwise_mcor(data.leftCols(2), w),
                  std::sqrt(phi.norm()),
                  1e-12);
    }
  }
}

TEST(test_tools_stats, mcor_is_close_to_the_maximal_correlation)
{
  // the correlation of the normal scores, for a Gaussian copula
  for (double rho : { -0.95, 0.0, 0.2, 0.7 }) {
    const Eigen::MatrixXd u = sample(BicopFamily::gaussian, rho, 10000, 7);
    const double cor = wdm::wdm(tools_stats::qnorm(u), "cor")(0, 1);
    EXPECT_NEAR(tools_stats::pairwise_mcor(u), std::fabs(cor), 0.05) << rho;
  }
  // one, for a variable and a function of it
  Eigen::MatrixXd u = tools_stats::simulate_uniform(1000, 2, false, { 7 });
  u.col(1) = (u.col(0).array() - 0.5).square();
  EXPECT_GT(tools_stats::pairwise_mcor(u), 0.95);
}

// It is symmetric, and a function of the ranks and of how often each pair of
// them occurs.
TEST(test_tools_stats, mcor_depends_on_the_weighted_ranks_only)
{
  const auto mcor = tools_stats::pairwise_mcor;
  const Eigen::MatrixXd x =
    tools_stats::to_pseudo_obs(sample(BicopFamily::gumbel, 1.2, 1000, 3));
  Eigen::VectorXd weights(1000);
  std::vector<Eigen::Index> rows;
  for (Eigen::Index i = 0; i < 1000; ++i) {
    weights(i) = static_cast<double>(i % 3);
    rows.insert(rows.end(), static_cast<size_t>(i % 3), i);
  }
  for (const Eigen::MatrixXd& u :
       { x, Eigen::MatrixXd(discretize(x, 9, 7).leftCols(2)) }) {
    const double weighted = mcor(u, weights);
    EXPECT_GT(std::fabs(weighted - mcor(u, {})), 1e-3);
    EXPECT_EQ(mcor(swap_pair(u), weights), weighted);
    EXPECT_EQ(mcor(u.array().exp(), weights), weighted);
    EXPECT_NEAR(mcor(u(rows, Eigen::all), {}), weighted, 1e-12);
    EXPECT_NEAR(mcor(u, 2.5 * weights), weighted, 1e-12);
    EXPECT_NEAR(
      mcor(u.colwise().reverse(), weights.reverse()), weighted, 1e-12);
  }
}

// Rounding errors do not look like dependence, and small samples have a maximal
// correlation as well.
TEST(test_tools_stats, mcor_of_degenerate_samples)
{
  for (Eigen::Index m : { 2, 3, 5, 10 }) { // a product grid
    Eigen::MatrixXd grid(m * m, 2);
    for (Eigen::Index i = 0; i < m; ++i) {
      for (Eigen::Index j = 0; j < m; ++j) {
        grid.row(i * m + j) << static_cast<double>(i), static_cast<double>(j);
      }
    }
    EXPECT_NEAR(tools_stats::pairwise_mcor(grid), 0.0, 1e-12) << m;
  }
  for (size_t n : { 2, 1000, 5000 }) {
    Eigen::MatrixXd x = tools_stats::simulate_uniform(n, 2, false, { 1 });
    const Eigen::VectorXd one = Eigen::VectorXd::Unit(x.rows(), 1);
    EXPECT_NEAR(tools_stats::pairwise_mcor(x, one), 0.0, 1e-12) << n;
    x.col(1).setConstant(0.3);
    EXPECT_NEAR(tools_stats::pairwise_mcor(x), 0.0, 1e-12) << n;
  }
  for (size_t n = 2; n <= 16; ++n) {
    for (int seed = 1; seed <= 20; ++seed) {
      const double mcor = tools_stats::pairwise_mcor(
        tools_stats::simulate_uniform(n, 2, false, { seed }));
      EXPECT_GE(mcor, 0.0) << n << ", " << seed;
      EXPECT_LE(mcor, 1.0) << n << ", " << seed;
    }
  }
  EXPECT_TRUE(
    (std::isnan)(tools_stats::pairwise_mcor(Eigen::MatrixXd::Ones(1, 2))));
}

TEST(test_tools_stats, dependence_measures_check_the_weights)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Eigen::MatrixXd u = tools_stats::simulate_uniform(50, 2, false, { 1 });
  const Eigen::VectorXd ones = Eigen::VectorXd::Ones(50);
  Eigen::VectorXd negative = ones, with_infinite = ones, missing = ones;
  negative(3) = -0.5;
  with_infinite(3) = std::numeric_limits<double>::infinity();
  missing(49) = nan;
  for (const auto& measure :
       { tools_stats::pairwise_mcor, tools_stats::pairwise_cxi }) {
    for (const Eigen::VectorXd& weights : { negative,
                                            with_infinite,
                                            Eigen::VectorXd::Zero(50).eval(),
                                            ones.head(49).eval() }) {
      EXPECT_ANY_THROW(measure(u, weights)) << weights.transpose();
    }
    // observations with a missing value or weight are dropped
    Eigen::MatrixXd incomplete = u;
    incomplete(48, 0) = nan;
    EXPECT_NEAR(
      measure(incomplete, missing), measure(u.topRows(48), {}), 1e-14);
  }
}

// The definition: `|t|^4 (|phi(t)|^2 - 2 noise)` summed over the integer
// frequencies `t` in a disk, for the radius up to 10 with the largest sum.
TEST(test_tools_stats, relative_curvature_is_the_sum_over_the_frequencies)
{
  const double rho = 0.6;
  for (size_t n : { 5, 300 }) {
    const Eigen::MatrixXd x =
      tools_stats::qnorm(sample(BicopFamily::clayton, 3.0, n, 2, 90));
    Eigen::VectorXd w = Eigen::VectorXd::LinSpaced(x.rows(), 0.0, 1.0);
    w /= w.sum();
    const Eigen::ArrayXd s = (x.col(0) + x.col(1)) / std::sqrt(2.0 + 2.0 * rho);
    const Eigen::ArrayXd d = (x.col(0) - x.col(1)) / std::sqrt(2.0 - 2.0 * rho);
    for (double noise : { 0.0, w.squaredNorm(), 1.0 }) {
      Eigen::VectorXd shells = Eigen::VectorXd::Zero(201); // by `|t|^2`
      for (int j = -10; j <= 10; ++j) {
        for (int k = -10; k <= 10; ++k) {
          const int t2 = j * j + k * k;
          const Eigen::ArrayXd angle = j * s + k * d;
          const double power = std::pow(w.dot(angle.cos().matrix()), 2) +
                               std::pow(w.dot(angle.sin().matrix()), 2);
          shells(t2) += t2 * t2 * (power - 2.0 * noise);
        }
      }
      double sum = 0.0, largest = 0.0;
      for (int t2 = 0; t2 <= 100; ++t2) {
        sum += shells(t2);
        largest = std::max(largest, sum);
      }
      const double expected = largest / (2.0 * 3.141592653589793);
      EXPECT_NEAR(tools_stats::relative_curvature(x, rho, w, noise),
                  expected,
                  1e-10 * (1.0 + expected))
        << "n = " << n << ", noise = " << noise;
    }
  }
}

TEST(test_tools_stats, cxi_works)
{
  std::vector<int> seeds = { 1, 2, 3, 4, 5 };
  Eigen::MatrixXd Z = tools_stats::simulate_uniform(2000, 2, false, seeds);
  Z = tools_stats::qnorm(Z);

  // under independence, xi is centered at zero
  EXPECT_NEAR(tools_stats::pairwise_cxi(Z), 0.0, 0.1);

  // a deterministic but non-monotonic relationship: Kendall's tau is blind to
  // it, xi is not
  Eigen::MatrixXd V(Z.rows(), 2);
  V.col(0) = Z.col(0);
  V.col(1) = Z.col(0).cwiseAbs2();
  EXPECT_NEAR(std::fabs(wdm::wdm(V, "tau")(0, 1)), 0.0, 0.1);
  EXPECT_GT(tools_stats::pairwise_cxi(V), 0.9);

  // the two directions differ substantially here, so taking the larger of
  // them is what makes the criterion independent of the column order
  double xi12 = wdm::wdm(V.col(0), V.col(1), "cxi");
  double xi21 = wdm::wdm(V.col(1), V.col(0), "cxi");
  EXPECT_GT(xi12 - xi21, 0.1);
  Eigen::MatrixXd V_swapped(V.rows(), 2);
  V_swapped.col(0) = V.col(1);
  V_swapped.col(1) = V.col(0);
  EXPECT_DOUBLE_EQ(tools_stats::pairwise_cxi(V),
                   tools_stats::pairwise_cxi(V_swapped));

  // uniform weights must not change anything, zero weights must drop rows
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(V.rows());
  EXPECT_NEAR(
    tools_stats::pairwise_cxi(V, weights), tools_stats::pairwise_cxi(V), 1e-10);
  weights.tail(V.rows() / 2) = Eigen::VectorXd::Zero(V.rows() / 2);
  EXPECT_NEAR(tools_stats::pairwise_cxi(V, weights),
              tools_stats::pairwise_cxi(V.topRows(V.rows() / 2)),
              0.05);

  // wdm breaks predictor ties at random but seeds that deterministically, so
  // the criterion must not vary between calls on the same data, nor between
  // the two column orders
  Eigen::MatrixXd tied(60, 2);
  for (Eigen::Index i = 0; i < tied.rows(); ++i) {
    tied(i, 0) = static_cast<double>(i / 12) / 5.0;
    tied(i, 1) = static_cast<double>(i % 12) / 11.0;
  }
  Eigen::MatrixXd tied_swapped(tied.rows(), 2);
  tied_swapped.col(0) = tied.col(1);
  tied_swapped.col(1) = tied.col(0);
  double tied_cxi = tools_stats::pairwise_cxi(tied);
  for (int rep = 0; rep < 5; ++rep) {
    EXPECT_DOUBLE_EQ(tools_stats::pairwise_cxi(tied), tied_cxi);
  }
  EXPECT_DOUBLE_EQ(tools_stats::pairwise_cxi(tied_swapped), tied_cxi);
}

TEST(test_tools_stats, seed_works)
{
  size_t d = 2;
  size_t n = 10;
  std::vector<int> v = { 1, 2, 3 };

  auto U1 = tools_stats::simulate_uniform(n, d);
  auto U2 = tools_stats::simulate_uniform(n, d, false, v);
  auto U3 = tools_stats::simulate_uniform(n, d, false, v);

  ASSERT_TRUE(U1.cwiseNotEqual(U2).all());
  ASSERT_TRUE(U2.cwiseEqual(U3).all());
}

TEST(test_tools_stats, degenerate_dimensions_throw)
{
  EXPECT_ANY_THROW(tools_stats::ghalton(0, 2));
  EXPECT_ANY_THROW(tools_stats::ghalton(2, 0));
  EXPECT_ANY_THROW(tools_stats::sobol(0, 2));
  EXPECT_ANY_THROW(tools_stats::sobol(2, 0));
  EXPECT_ANY_THROW(tools_stats::simulate_uniform(0, 2));
  EXPECT_ANY_THROW(tools_stats::simulate_uniform(0, 2, true));
}

// Ranking pseudo-observations again gives them back, with their order read off
// their values or found by sorting.
TEST(test_tools_stats, pseudo_obs_of_a_pair_keep_their_ranks)
{
  for (int n : { 1, 2, 11, 500 }) {
    const Eigen::MatrixXd u = tools_stats::simulate_uniform(n, 2, false, { 7 });
    const Eigen::MatrixXd ranked = tools_stats::to_pseudo_obs(u);
    // ranks up to a small error, and in one column only
    const Eigen::MatrixXd close =
      ranked.array() + (u.array() - 0.5) * 0.9 / (n + 1.0);
    Eigen::MatrixXd mixed = ranked;
    mixed.col(1) = u.col(1);
    for (const auto& x : { ranked, u, close, mixed }) {
      EXPECT_EQ(tools_stats::pair_soft_pseudo_obs(x, {}, 0.0), ranked) << n;
    }
    // weighted ranks are others
    const Eigen::VectorXd weights = 0.5 + u.col(0).array();
    EXPECT_EQ(tools_stats::pair_soft_pseudo_obs(ranked, weights, 0.0, { 5 }),
              tools_stats::to_pseudo_obs(ranked, "random", weights, { 5 }));
  }
}

// The soft ranks are wdm's; this checks the scale and the seeds passed to them.
TEST(test_tools_stats, pseudo_obs_with_a_scale)
{
  const double scale = tools_stats::default_soft_scale();
  // the ranks of values that are further apart, or equal
  Eigen::MatrixXd x(8, 1);
  x << 0.3, 0.1, 0.7, 0.3, 0.5, 0.3, 0.9, 0.2;
  for (const std::string ties : { "average", "random" }) {
    EXPECT_EQ(tools_stats::to_pseudo_obs(x, ties, {}, { 5 }, scale),
              tools_stats::to_pseudo_obs(x, ties, {}, { 5 }))
      << ties;
  }
  // a shift far below the scale barely moves them
  Eigen::MatrixXd y(400, 2);
  for (int i = 0; i < 400; ++i) {
    y.row(i).setConstant((i % 50) / 50.0);
    y.row(i) += Eigen::RowVector2d((i % 7) - 3, (i % 5) - 2) * 1e-13;
  }
  const auto soft = [&](Eigen::Index j) {
    return tools_stats::to_pseudo_obs(y.col(j), "random", {}, { 5 }, scale);
  };
  EXPECT_TRUE(all_close(soft(0), soft(1), 0.0, 1e-6));
}

// Two columns tied in the same rows are not ordered alike.
TEST(test_tools_stats, seeded_random_ties_differ_between_columns)
{
  const Eigen::MatrixXd u = tools_stats::to_pseudo_obs(
    Eigen::MatrixXd::Ones(200, 2), "random", {}, { 1 });
  EXPECT_FALSE(u.col(0).isApprox(u.col(1)));
}

TEST(test_tools_stats, dpqnorm_work)
{
  auto dnorm_boost = [](const Eigen::MatrixXd& x) {
    boost::math::normal dist;
    auto f = [&dist](double y) { return boost::math::pdf(dist, y); };
    return tools_eigen::unaryExpr_or_nan(x, f);
  };

  auto pnorm_boost = [](const Eigen::MatrixXd& x) {
    boost::math::normal dist;
    auto f = [&dist](double y) { return boost::math::cdf(dist, y); };
    return tools_eigen::unaryExpr_or_nan(x, f);
  };

  auto qnorm_boost = [](const Eigen::MatrixXd& x) {
    boost::math::normal dist;
    auto f = [&dist](double y) { return boost::math::quantile(dist, y); };
    return tools_eigen::unaryExpr_or_nan(x, f);
  };

  // linspace from -5 to 5 (1000 points)
  Eigen::VectorXd X = Eigen::VectorXd::LinSpaced(1000, -5, 5);

  // tools_stats::dnorm is the same as dnorm_boost
  auto d1 = tools_stats::dnorm(X);
  auto d2 = dnorm_boost(X);
  ASSERT_TRUE(all_close(d1, d2, 1e-6, 1e-6));

  // tools_stats::pnorm is the same as pnorm_boost
  auto p1 = tools_stats::pnorm(X);
  auto p2 = pnorm_boost(X);
  ASSERT_TRUE(all_close(p1, p2, 1e-6, 1e-6));

  // tools_stats::qnorm is the same as qnorm_boost
  auto q1 = tools_stats::qnorm(p1);
  auto q2 = qnorm_boost(p1);
  ASSERT_TRUE(all_close(q1, q2, 1e-6, 1e-6));
}

TEST(test_tools_stats, dpqnorm_are_nan_safe)
{
  Eigen::VectorXd X = Eigen::VectorXd::Random(10);
  X(0) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_NO_THROW(tools_stats::dnorm(X));
  EXPECT_NO_THROW(tools_stats::pnorm(X));
  EXPECT_NO_THROW(tools_stats::qnorm(tools_stats::pnorm(X)));
}

// Each position of an array gets the same tail, through the subnormal numbers
// to zero: vectorized and scalar evaluations agree.
TEST(test_tools_stats, dnorm_underflows_in_the_tails)
{
  const double inf = std::numeric_limits<double>::infinity();
  const double smallest = std::numeric_limits<double>::denorm_min();
  for (double x : { 1.0, 37.0, 38.0, 38.5, 39.0, 1e200, inf }) {
    const double expected = 0.3989422804014327 * std::exp(-0.5 * x * x);
    for (Eigen::Index n = 1; n <= 17; ++n) {
      EXPECT_TRUE(
        all_close(tools_stats::dnorm(Eigen::VectorXd::Constant(n, -x)),
                  Eigen::VectorXd::Constant(n, expected),
                  1e-14,
                  smallest))
        << "x = " << x << ", n = " << n;
    }
  }
}

// The normal CDF saturates at 0 and 1 far in the tails, including at
// infinite arguments, and passes NaN through.
TEST(test_tools_stats, pnorm_saturates_in_the_tails)
{
  const double inf = std::numeric_limits<double>::infinity();
  Eigen::VectorXd X(6);
  X << inf, -inf, 1e300, -1e300, 50.0, -50.0;
  Eigen::VectorXd expected(6);
  expected << 1, 0, 1, 0, 1, 0;
  EXPECT_EQ(tools_stats::pnorm(X), expected);

  Eigen::VectorXd nan =
    Eigen::VectorXd::Constant(1, std::numeric_limits<double>::quiet_NaN());
  EXPECT_TRUE(std::isnan(tools_stats::pnorm(nan)(0)));
}

// The covering finds the samples between the bounds, also after some of them
// have moved. Samples and bounds lie on the edges of boxes and of the unit
// square, and bounds beyond it.
TEST(test_tools_stats, box_covering_finds_the_samples_between_the_bounds)
{
  const Eigen::Index n = 200;
  const auto tenths = [&](size_t d, int seed) {
    return Eigen::MatrixXd(
      (12.0 * tools_stats::simulate_uniform(n, d, false, { seed }).array())
          .floor() /
        10.0 -
      0.1);
  };
  const Eigen::MatrixXd moved = tenths(2, 2).cwiseMax(0.0).cwiseMin(1.0);
  const Eigen::MatrixXd corners = tenths(4, 3);
  for (uint16_t n_boxes : std::vector<uint16_t>{ 1, 2, 7, 10, 40 }) {
    Eigen::MatrixXd u = tools_stats::simulate_uniform(n, 2, false, { 1 });
    tools_stats::BoxCovering covering(u, n_boxes);
    for (Eigen::Index i = 0; i < n; ++i) {
      covering.swap_sample(static_cast<size_t>(i), moved.row(i));
      u.row(i) = moved.row(i);
      const Eigen::RowVector2d a = corners.row(i).head(2);
      const Eigen::RowVector2d b = corners.row(i).tail(2);
      std::vector<size_t> expected;
      for (Eigen::Index k = 0; k < n; ++k) {
        if ((u.row(k).array() >= a.cwiseMin(b).array()).all() &&
            (u.row(k).array() <= a.cwiseMax(b).array()).all()) {
          expected.push_back(static_cast<size_t>(k));
        }
      }
      auto indices = covering.get_box_indices(a.cwiseMin(b), a.cwiseMax(b));
      std::sort(indices.begin(), indices.end());
      EXPECT_EQ(indices, expected) << n_boxes << " boxes, sample " << i;
    }
  }
}

TEST(test_tools_stats, dpt_are_nan_safe)
{
  Eigen::VectorXd X = Eigen::VectorXd::Random(10);
  X(0) = std::numeric_limits<double>::quiet_NaN();
  double nu = 4.0;
  EXPECT_NO_THROW(tools_stats::dt(X, nu));
  EXPECT_NO_THROW(tools_stats::pt(X, nu));
  EXPECT_NO_THROW(tools_stats::qt(tools_stats::pt(X, nu), nu));
}

TEST(test_tools_stats, pbvt_and_pbvnorm_are_nan_safe)
{
  Eigen::MatrixXd X = Eigen::MatrixXd::Random(10, 2);
  X(0) = std::numeric_limits<double>::quiet_NaN();
  double rho = -0.95;
  int nu = 5;
  EXPECT_NO_THROW(tools_stats::pbvt(X, nu, rho));
  EXPECT_NO_THROW(tools_stats::pbvnorm(X, rho));
}

// The draws are a fixed sequence, indexed by the position of a column, so only
// a canonical order gives a pair and its flip the same latent sample.
TEST(test_tools_stats, find_latent_sample_belongs_to_the_pair)
{
  const Eigen::MatrixXd u =
    discretize(sample(BicopFamily::gaussian, 0.7, 300, 5), 8, 8);
  const Eigen::MatrixXd latent = tools_stats::find_latent_sample(u, 0.2);
  EXPECT_EQ(latent.rows(), 300);
  EXPECT_EQ(latent.cols(), 2);
  EXPECT_EQ(tools_stats::find_latent_sample(u, 0.2), latent);
  EXPECT_EQ(swap_pair(tools_stats::find_latent_sample(swap_pair(u), 0.2)),
            latent);
  EXPECT_THROW(tools_stats::find_latent_sample(u.leftCols(2), 0.2),
               std::runtime_error);
  // more sweeps than a short integer can count
  EXPECT_EQ(tools_stats::find_latent_sample(u.topRows(2), 0.1, 70000).rows(),
            2);
}

// Golden-value regression guards for the performance work: these pin the
// exact output streams/values of deterministic numerical routines. The
// reference values were generated from the pre-optimization implementation;
// optimizations classified "bit-identical" must keep matching them.
TEST(test_tools_stats, golden_qrng_streams)
{
  Eigen::MatrixXd ghalton_exp(8, 5);
  // clang-format off
  ghalton_exp <<
    0.50872809253633022, 0.88590955577006536, 0.17918644809253989, 0.87640347244944372, 0.23008731673957963,
    0.0087280925363302231, 0.21924288910339865, 0.7791864480925399, 0.30497490102087232, 0.59372368037594336,
    0.75872809253633022, 0.55257622243673199, 0.37918644809253987, 0.73354632959230082, 0.9573600440123069,
    0.25872809253633022, 0.99702066688117641, 0.97918644809253996, 0.16211775816372945, 0.32099640764867055,
    0.63372809253633022, 0.33035400021450972, 0.57918644809253994, 0.59068918673515802, 0.68463277128503419,
    0.13372809253633022, 0.66368733354784304, 0.099186448092539903, 0.019260615306586598, 0.048269134921397838,
    0.88372809253633022, 0.7747984446589542, 0.69918644809253983, 0.44783204387801517, 0.41190549855776148,
    0.38372809253633022, 0.10813177799228753, 0.29918644809253991, 0.93762796224536216, 0.77554186219412502;
  // clang-format on
  EXPECT_TRUE(
    all_close(tools_stats::ghalton(8, 5, { 5 }), ghalton_exp, 1e-14, 1e-14));

  Eigen::MatrixXd sobol_exp(8, 5);
  // clang-format off
  sobol_exp <<
    0.8847676906734705, 0.78288133232854307, 0.067851732717826962, 0.97652392741292715, 0.19036572566255927,
    0.3847676906734705, 0.28288133232854307, 0.56785173271782696, 0.47652392741292715, 0.69036572566255927,
    0.1347676906734705, 0.53288133232854307, 0.31785173271782696, 0.72652392741292715, 0.94036572566255927,
    0.6347676906734705, 0.032881332328543067, 0.81785173271782696, 0.22652392741292715, 0.44036572566255927,
    0.5097676906734705, 0.65788133232854307, 0.69285173271782696, 0.10152392741292715, 0.31536572566255927,
    0.0097676906734704971, 0.15788133232854307, 0.19285173271782696, 0.60152392741292715, 0.81536572566255927,
    0.2597676906734705, 0.90788133232854307, 0.94285173271782696, 0.35152392741292715, 0.56536572566255927,
    0.7597676906734705, 0.40788133232854307, 0.44285173271782696, 0.85152392741292715, 0.065365725662559271;
  // clang-format on
  EXPECT_TRUE(
    all_close(tools_stats::sobol(8, 5, { 5 }), sobol_exp, 1e-14, 1e-14));

  Eigen::MatrixXd unif_exp(8, 3);
  // clang-format off
  unif_exp <<
    0.88476769087967477, 0.10514992517358379, 0.97992718237261922,
    0.78288133251974346, 0.49710885877081101, 0.2111646659552131,
    0.067851732742982507, 0.43421882315334837, 0.69873678327599209,
    0.97652392764243179, 0.8259919308511583, 0.18496739747148594,
    0.19036572580237776, 0.48365020736264719, 0.13959733959910037,
    0.49468548323448325, 0.93642072859966208, 0.73217458711859484,
    0.62834115885250064, 0.86105880271030555, 0.84886235113604314,
    0.94386291351146689, 0.43112278247608815, 0.28077161281111263;
  // clang-format on
  EXPECT_TRUE(all_close(
    tools_stats::simulate_uniform(8, 3, false, { 5 }), unif_exp, 1e-14, 1e-14));

  Eigen::MatrixXd unif_qrng_exp(8, 3);
  // clang-format off
  unif_qrng_exp <<
    0.89059707918204367, 0.76444954341647342, 0.087747554984608137,
    0.39059707918204367, 0.097782876749806666, 0.68774755498460816,
    0.64059707918204367, 0.43111621008313999, 0.28774755498460813,
    0.14059707918204367, 0.87556065452758436, 0.88774755498460822,
    0.76559707918204367, 0.20889398786091776, 0.48774755498460809,
    0.26559707918204367, 0.5422273211942511, 0.0077475549846081366,
    0.51559707918204367, 0.98667176563869552, 0.60774755498460808,
    0.015597079182043672, 0.32000509897202889, 0.20774755498460812;
  // clang-format on
  EXPECT_TRUE(all_close(tools_stats::simulate_uniform(8, 3, true, { 5 }),
                        unif_qrng_exp,
                        1e-14,
                        1e-14));
}

TEST(test_tools_stats, golden_genz_kernels)
{
  Eigen::MatrixXd z(5, 2);
  // clang-format off
  z << -1.5, -0.5,
        0.0,  0.7,
        1.2, -2.1,
        2.5,  2.5,
       -0.3,  0.1;
  // clang-format on

  Eigen::VectorXd pbvnorm_05(5), pbvnorm_095(5), pbvt_4(5), pbvt_5(5);
  pbvnorm_05 << 0.046836527008394177, 0.44264120431058773, 0.01781391095522011,
    0.98825003409597401, 0.28443362319937548;
  pbvnorm_095 << 0.066790910076327439, 0.49943713401311252,
    0.017864420562816556, 0.99162723035221656, 0.37588082262768707;
  pbvt_4 << 0.071401026241030285, 0.43407568687068981, 0.048897595354819315,
    0.94393981082369438, 0.28708460935999386;
  pbvt_5 << 0.018620689838265002, 0.33309924773333083, 0.026605698240605276,
    0.94645806141370081, 0.16204495416733036;

  EXPECT_TRUE(
    all_close(tools_stats::pbvnorm(z, 0.5), pbvnorm_05, 1e-12, 1e-12));
  EXPECT_TRUE(
    all_close(tools_stats::pbvnorm(z, 0.95), pbvnorm_095, 1e-12, 1e-12));
  EXPECT_TRUE(all_close(tools_stats::pbvt(z, 4, 0.5), pbvt_4, 1e-12, 1e-12));
  EXPECT_TRUE(all_close(tools_stats::pbvt(z, 5, -0.3), pbvt_5, 1e-12, 1e-12));
}

TEST(test_tools_stats, golden_pseudo_obs)
{
  Eigen::MatrixXd x(10, 2);
  // clang-format off
  x << 0.1, 0.9,  0.3, 0.3,  0.3, 0.5,  0.7, 0.1,  0.2, 0.2,
       0.9, 0.6,  0.5, 0.6,  0.5, 0.8,  0.8, 0.4,  0.4, 0.7;
  // clang-format on
  Eigen::VectorXd w = Eigen::VectorXd::LinSpaced(10, 0.5, 1.5);

  Eigen::MatrixXd weighted_exp(10, 2);
  // clang-format off
  weighted_exp <<
    0.045454545454545456, 0.90909090909090906,
    0.2196969696969697, 0.21717171717171715,
    0.2196969696969697, 0.40909090909090912,
    0.68686868686868674, 0.075757575757575746,
    0.1313131313131313, 0.1616161616161616,
    0.90909090909090895, 0.55808080808080807,
    0.55303030303030309, 0.55808080808080807,
    0.55303030303030309, 0.86363636363636365,
    0.81313131313131304, 0.34343434343434343,
    0.3888888888888889, 0.7474747474747474;
  // clang-format on
  EXPECT_TRUE(all_close(
    tools_stats::to_pseudo_obs(x, "average", w), weighted_exp, 1e-14, 1e-14));

  Eigen::MatrixXd random_exp(10, 2);
  // clang-format off
  random_exp <<
    0.090909090909090912, 0.90909090909090906,
    0.27272727272727271, 0.27272727272727271,
    0.36363636363636365, 0.45454545454545453,
    0.72727272727272729, 0.090909090909090912,
    0.18181818181818182, 0.18181818181818182,
    0.90909090909090906, 0.63636363636363635,
    0.63636363636363635, 0.54545454545454541,
    0.54545454545454541, 0.81818181818181823,
    0.81818181818181823, 0.36363636363636365,
    0.45454545454545453, 0.72727272727272729;
  // clang-format on
  auto random_obs =
    tools_stats::to_pseudo_obs(x, "random", Eigen::VectorXd(), { 17 });
  EXPECT_TRUE(all_close(random_obs, random_exp, 1e-14, 1e-14));

  // `"random"` breaks ties, so each column is a permutation of
  // 1 / (n + 1), ..., n / (n + 1); golden values alone would not catch a tie
  // group collapsing onto one rank.
  double n = static_cast<double>(x.rows());
  for (Eigen::Index j = 0; j < random_obs.cols(); ++j) {
    Eigen::VectorXd sorted = random_obs.col(j);
    std::sort(sorted.data(), sorted.data() + sorted.size());
    for (Eigen::Index i = 0; i < sorted.size(); ++i) {
      EXPECT_NEAR(sorted(i), (static_cast<double>(i) + 1.0) / (n + 1.0), 1e-14);
    }
  }
}
}

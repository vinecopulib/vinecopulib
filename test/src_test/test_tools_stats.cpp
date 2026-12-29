// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "include/test_utils.hpp"
#include "gtest/gtest.h"
#include <algorithm>
#include <vector>
#include <vinecopulib.hpp>

namespace test_tools_stats {

using namespace vinecopulib;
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

TEST(test_tools_stats, mcor_works)
{
  std::vector<int> seeds = { 1, 2, 3, 4, 5 };
  Eigen::MatrixXd Z = tools_stats::simulate_uniform(10000, 2, true, seeds);
  Z = tools_stats::qnorm(Z);
  Z.block(0, 1, 5000, 1) =
    Z.block(0, 1, 5000, 1) + Z.block(0, 0, 5000, 1).cwiseAbs2();
  auto a1 = tools_stats::pairwise_mcor(Z);
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(10000);
  auto a2 = tools_stats::pairwise_mcor(Z, weights);
  ASSERT_TRUE(std::fabs(a1 - a2) < 1e-4);

  a1 = tools_stats::pairwise_mcor(Z.block(0, 0, 5000, 2));
  weights.block(5000, 0, 5000, 1) = Eigen::VectorXd::Zero(5000);
  a2 = tools_stats::pairwise_mcor(Z, weights);
  ASSERT_TRUE(std::fabs(a1 - a2) < 0.05);
}

namespace {

//! `tools_stats::ace()` by the algorithm it is named after: alternating ridge
//! regressions on the cosines of the ranks, with explicit smoother matrices.
struct AceReference
{
  Eigen::MatrixXd smoother[2];
  Eigen::VectorXd w;

  AceReference(const Eigen::MatrixXd& x, const Eigen::VectorXd& weights)
    : w(weights / weights.sum())
  {
    const Eigen::Index n = x.rows();
    for (Eigen::Index j = 0; j < 2; ++j) {
      Eigen::MatrixXd cosines(n, 5);
      for (Eigen::Index i = 0; i < n; ++i) {
        const auto diff = x.col(j).array() - x(i, j);
        const double rank = (diff < 0.0).select(w, 0.0).sum() +
                            0.5 * (diff == 0.0).select(w, 0.0).sum();
        for (int k = 0; k < 5; ++k) {
          cosines(i, k) = std::cos((k + 1) * 3.141592653589793 * rank);
        }
      }
      cosines.rowwise() -= (w.transpose() * cosines).eval();
      Eigen::MatrixXd cov = cosines.transpose() * w.asDiagonal() * cosines;
      for (int k = 0; k < 5; ++k) {
        cov(k, k) += 0.01 * std::pow(k + 1, 4);
      }
      smoother[j] =
        cosines * cov.ldlt().solve(cosines.transpose() * w.asDiagonal());
    }
  }

  Eigen::MatrixXd iterate(int rounds) const
  {
    Eigen::MatrixXd phi(w.size(), 2);
    phi.col(0) = smoother[0] * Eigen::VectorXd::Random(w.size());
    for (int round = 0; round < rounds; ++round) {
      for (Eigen::Index to : { 1, 0 }) {
        phi.col(to) = smoother[to] * phi.col(1 - to);
        phi.col(to) /= std::sqrt(w.dot(phi.col(to).cwiseAbs2()));
      }
    }
    return phi;
  }
};

} // namespace

TEST(test_tools_stats, ace_is_the_limit_of_alternating_regressions)
{
  const Bicop cop(
    BicopFamily::clayton, 0, Eigen::MatrixXd::Constant(1, 1, 1.5));
  const Eigen::MatrixXd x = cop.simulate(80, false, { 9 });
  const Eigen::MatrixXd tied = (6.0 * x).array().ceil();
  const Eigen::VectorXd ones = Eigen::VectorXd::Ones(80);
  const Eigen::VectorXd weights =
    0.2 + tools_stats::simulate_uniform(80, 1, false, { 4 }).array();
  for (const auto& data : { x, tied }) {
    for (const auto& w : { ones, weights }) {
      const AceReference reference(data, w);

      // self-adjoint, positive semi-definite and no expansion in the inner
      // product of the weights: the regressions converge without oscillating
      const Eigen::VectorXd root = reference.w.cwiseSqrt();
      for (const auto& smoother : reference.smoother) {
        const Eigen::MatrixXd s =
          root.asDiagonal() * smoother * root.cwiseInverse().asDiagonal();
        EXPECT_LE((s - s.transpose()).cwiseAbs().maxCoeff(), 1e-14);
        const Eigen::VectorXd values =
          Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(s).eigenvalues();
        EXPECT_GE(values.minCoeff(), -1e-14);
        EXPECT_LE(values.maxCoeff(), 1.0);
      }

      const Eigen::MatrixXd phi = tools_stats::ace(data, w);
      Eigen::MatrixXd limit = reference.iterate(200);
      limit *= (limit.col(0).dot(phi.col(0)) > 0.0) ? 1.0 : -1.0;
      EXPECT_LE((phi - limit).cwiseAbs().maxCoeff(), 1e-10);

      // standardized, and in the direction of the first variable
      for (Eigen::Index j = 0; j < 2; ++j) {
        EXPECT_NEAR(reference.w.dot(phi.col(j)), 0.0, 1e-14);
        EXPECT_NEAR(reference.w.dot(phi.col(j).cwiseAbs2()), 1.0, 1e-14);
      }
      EXPECT_GT(phi.col(0).dot(reference.w.cwiseProduct(data.col(0))), 0.0);
      EXPECT_NEAR(tools_stats::pairwise_mcor(data, w),
                  reference.w.dot(phi.col(0).cwiseProduct(phi.col(1))),
                  1e-14);
    }
  }
}

// Under weak dependence, several pairs of transforms are almost equally
// correlated. The result is the best one, whichever row comes first.
TEST(test_tools_stats, mcor_and_tll_fits_do_not_depend_on_the_order_of_the_rows)
{
  FitControlsBicop controls({ BicopFamily::tll });
  for (int seed = 1; seed <= 30; ++seed) {
    const Eigen::MatrixXd u =
      tools_stats::simulate_uniform(100, 2, false, { seed });
    const Eigen::VectorXd weights =
      0.5 + tools_stats::simulate_uniform(100, 1, false, { seed, 1 }).array();
    const Eigen::MatrixXd reversed = u.colwise().reverse();

    const double mcor = tools_stats::pairwise_mcor(u);
    EXPECT_GE(mcor, 0.0);
    EXPECT_LE(mcor, 1.0);
    EXPECT_NEAR(tools_stats::pairwise_mcor(reversed), mcor, 1e-12);
    EXPECT_NEAR(tools_stats::pairwise_mcor(reversed, weights.reverse()),
                tools_stats::pairwise_mcor(u, weights),
                1e-12);

    Bicop fit(BicopFamily::tll), refit(BicopFamily::tll);
    fit.fit(u, controls);
    refit.fit(reversed, controls);
    EXPECT_NEAR(fit.get_loglik(), refit.get_loglik(), 1e-9) << seed;
  }
}

TEST(test_tools_stats, mcor_is_close_to_the_maximal_correlation)
{
  // the correlation of the normal scores, for a Gaussian copula
  for (double rho : { -0.95, -0.5, 0.0, 0.2, 0.7, 0.99 }) {
    const Bicop cop(
      BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, rho));
    const Eigen::MatrixXd u = cop.simulate(10000, false, { 7 });
    const double cor = wdm::wdm(tools_stats::qnorm(u), "cor")(0, 1);
    EXPECT_NEAR(tools_stats::pairwise_mcor(u), std::fabs(cor), 0.05)
      << "rho = " << rho;
  }

  // one, for a variable and a function of it, monotone or not
  const Eigen::VectorXd u =
    tools_stats::simulate_uniform(1000, 1, false, { 7 });
  Eigen::MatrixXd x(1000, 2);
  for (const Eigen::ArrayXd& y :
       { Eigen::ArrayXd(-u.array().cube()),
         Eigen::ArrayXd((u.array() - 0.5).square()) }) {
    x << u, y.matrix();
    EXPECT_GT(tools_stats::pairwise_mcor(x), 0.95);
  }
}

// Dependence that has a weak trend and a strong part without one. A smoother
// as stiff as a straight line only finds the trend.
TEST(test_tools_stats, mcor_finds_dependence_beside_a_trend)
{
  const size_t n = 10000;
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(n, 2, false, { 7 });
  const Eigen::ArrayXd noise = tools_stats::qnorm(u).col(1).array();

  // correlation 0.95 for 65% of the observations and -0.95 for the others
  Eigen::MatrixXd mixture =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.95))
      .simulate(n, false, { 8 });
  mixture.col(1) = (u.col(0).array() < 0.65)
                     .select(mixture.col(1), 1.0 - mixture.col(1).array());
  // both the correlation of the normal scores, 0.285, and that of their
  // squares, 0.95^2 = 0.9025, are canonical correlations
  EXPECT_NEAR(tools_stats::pairwise_mcor(mixture), 0.9025, 0.1);

  // the fractional part of 2 u, plus noise
  Eigen::MatrixXd saw = u;
  saw.col(1) =
    2.0 * u.col(0).array() - (2.0 * u.col(0).array()).floor() + 0.05 * noise;
  EXPECT_GT(tools_stats::pairwise_mcor(saw), 0.75);
}

TEST(test_tools_stats, dependence_measures_check_the_weights)
{
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(50, 2, false, { 1 });
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double infinite = std::numeric_limits<double>::infinity();
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(50);
  for (double weight : { -0.5, infinite }) {
    weights(3) = weight;
    EXPECT_ANY_THROW(tools_stats::pairwise_mcor(u, weights)) << weight;
    EXPECT_ANY_THROW(tools_stats::pairwise_cxi(u, weights)) << weight;
    EXPECT_ANY_THROW(tools_stats::ace(u, weights)) << weight;
  }
  weights.setZero();
  EXPECT_ANY_THROW(tools_stats::pairwise_mcor(u, weights));
  EXPECT_ANY_THROW(tools_stats::pairwise_cxi(u, weights));
  EXPECT_ANY_THROW(tools_stats::ace(u, weights));
  EXPECT_ANY_THROW(tools_stats::pairwise_mcor(u, weights.head(49)));

  // observations with a missing value or weight are dropped
  weights.setOnes();
  weights(49) = nan;
  Eigen::MatrixXd incomplete = u;
  incomplete(48, 0) = nan;
  EXPECT_NEAR(tools_stats::pairwise_mcor(incomplete, weights),
              tools_stats::pairwise_mcor(u.topRows(48)),
              1e-14);
  EXPECT_NEAR(tools_stats::pairwise_cxi(incomplete, weights),
              tools_stats::pairwise_cxi(u.topRows(48)),
              1e-14);
  EXPECT_ANY_THROW(tools_stats::ace(u, weights));

  EXPECT_TRUE((std::isnan)(tools_stats::pairwise_mcor(u.topRows(1))));
}

TEST(test_tools_stats, ace_weights_count_observations)
{
  const Bicop cop(BicopFamily::gumbel, 0, Eigen::MatrixXd::Constant(1, 1, 1.5));
  const Eigen::MatrixXd x = cop.simulate(100, false, { 3 });
  const Eigen::MatrixXd phi = tools_stats::ace(x);
  EXPECT_LE((tools_stats::ace(x, Eigen::VectorXd::Constant(100, 2.5)) - phi)
              .cwiseAbs()
              .maxCoeff(),
            1e-12);

  // rows with weight 0, 1 and 2, against the rows left out or repeated
  Eigen::VectorXd weights(100);
  Eigen::MatrixXd repeated(99, 2);
  Eigen::Index k = 0;
  for (Eigen::Index i = 0; i < 100; ++i) {
    weights(i) = static_cast<double>(i % 3);
    for (Eigen::Index copy = 0; copy < i % 3; ++copy) {
      repeated.row(k++) = x.row(i);
    }
  }
  ASSERT_EQ(k, 99);
  EXPECT_NEAR(tools_stats::pairwise_mcor(x, weights),
              tools_stats::pairwise_mcor(repeated),
              1e-12);

  EXPECT_ANY_THROW(tools_stats::ace(x, Eigen::VectorXd::Ones(99)));
}

// only the order of the values matters, and pseudo-observations hold it
TEST(test_tools_stats, ace_depends_on_the_ranks_only)
{
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(200, 2, false, { 8 });
  const Eigen::MatrixXd phi = tools_stats::ace(u);
  EXPECT_EQ(tools_stats::ace(tools_stats::qnorm(u)), phi);
  EXPECT_EQ(tools_stats::ace(tools_stats::to_pseudo_obs(u)), phi);

  const Eigen::VectorXd weights = Eigen::VectorXd::LinSpaced(200, 0.5, 2.0);
  for (const auto& w : { Eigen::VectorXd(), weights }) {
    EXPECT_NEAR(tools_stats::pseudo_obs_mcor(
                  tools_stats::to_pseudo_obs(u, "average", w), w),
                tools_stats::pairwise_mcor(u, w),
                1e-14);
  }
}

// Samples that look the same after a quarter turn have two equally good pairs
// of transforms, and a product grid has none. Rounding must not decide.
TEST(test_tools_stats, mcor_of_symmetric_samples_is_not_rounding)
{
  // all twelve such permutations of size eight: four points per orbit
  int count = 0;
  Eigen::VectorXi p = Eigen::VectorXi::LinSpaced(8, 0, 7);
  do {
    bool symmetric = true;
    for (int i = 0; i < 8; ++i) {
      symmetric = symmetric && (p(p(i)) == 7 - i);
    }
    if (!symmetric) {
      continue;
    }
    ++count;
    Eigen::MatrixXd x(8, 2);
    x << Eigen::VectorXd::LinSpaced(8, 1.0, 8.0), p.cast<double>();
    const double mcor = tools_stats::pairwise_mcor(x);
    Eigen::MatrixXd rows = x;
    Eigen::MatrixXd mirrored = x;
    mirrored.col(1) *= -1.0;
    for (Eigen::Index shift = 1; shift < 8; ++shift) {
      rows << x.bottomRows(8 - shift), x.topRows(shift);
      EXPECT_NEAR(tools_stats::pairwise_mcor(rows), mcor, 1e-12);
    }
    EXPECT_NEAR(tools_stats::pairwise_mcor(mirrored), mcor, 1e-12);
  } while (std::next_permutation(p.data(), p.data() + p.size()));
  EXPECT_EQ(count, 12);

  // independent in the sample
  for (Eigen::Index m : { 2, 3, 5, 7, 10 }) {
    Eigen::MatrixXd grid(m * m, 2);
    for (Eigen::Index i = 0; i < m; ++i) {
      for (Eigen::Index j = 0; j < m; ++j) {
        grid.row(i * m + j) << static_cast<double>(i), static_cast<double>(j);
      }
    }
    EXPECT_NEAR(tools_stats::pairwise_mcor(grid), 0.0, 1e-12) << "m = " << m;
  }
}

TEST(test_tools_stats, ace_handles_small_and_constant_samples)
{
  for (Eigen::Index n = 2; n <= 16; ++n) {
    const Eigen::VectorXd weights = Eigen::VectorXd::LinSpaced(n, 0.5, 1.5);
    for (int seed = 1; seed <= 20; ++seed) {
      const Eigen::MatrixXd u = tools_stats::simulate_uniform(
        static_cast<size_t>(n), 2, false, { seed });
      for (const auto& w : { Eigen::VectorXd(), weights }) {
        const double mcor = tools_stats::pairwise_mcor(u, w);
        EXPECT_GE(mcor, 0.0) << "n = " << n << ", seed = " << seed;
        EXPECT_LE(mcor, 1.0) << "n = " << n << ", seed = " << seed;
      }
    }
  }

  // nothing to transform: a single observation, a constant variable, or all
  // the weight on one value
  Eigen::MatrixXd x = tools_stats::simulate_uniform(1000, 2, false, { 1 });
  EXPECT_EQ(tools_stats::ace(x.topRows(1)), Eigen::MatrixXd::Zero(1, 2));
  EXPECT_EQ(tools_stats::ace(x, Eigen::VectorXd::Unit(1000, 5)),
            Eigen::MatrixXd::Zero(1000, 2));
  x.col(1).setConstant(0.3);
  EXPECT_EQ(tools_stats::ace(x), Eigen::MatrixXd::Zero(1000, 2));
  EXPECT_EQ(tools_stats::pairwise_mcor(x), 0.0);

  // also where the rounding errors of many observations add up
  x = tools_stats::simulate_uniform(5000, 2, false, { 2 });
  x.col(1).setConstant(0.3);
  EXPECT_EQ(tools_stats::pairwise_mcor(x), 0.0);

  // next to all the weight on one value is not all of it
  x.col(1).tail(1).setConstant(0.7);
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(5000);
  weights(4999) = 5e-10;
  EXPECT_GT(tools_stats::pairwise_mcor(x, weights), 0.0);
}

namespace {

//! Normal scores of a sample, and the curvature of its density for equal
//! weights without repeated rows.
double
curvature_of(const Eigen::MatrixXd& x)
{
  const Eigen::MatrixXd z = tools_stats::qnorm(tools_stats::to_pseudo_obs(x));
  const Eigen::Index n = z.rows();
  const double share = 1.0 / static_cast<double>(n);
  return tools_stats::relative_curvature(
    z, wdm::wdm(z, "cor")(0, 1), Eigen::VectorXd::Constant(n, share), share);
}

} // namespace

// The definition: `|t|^4 (|phi(t)|^2 - 2 noise)` summed over the integer
// frequencies `t` in a disk, for the radius up to 10 with the largest sum.
TEST(test_tools_stats, relative_curvature_is_the_sum_over_the_frequencies)
{
  const double rho = 0.6;
  for (Eigen::Index n : { 5, 300 }) {
    const Eigen::MatrixXd x = tools_stats::qnorm(
      Bicop(BicopFamily::clayton, 90, Eigen::MatrixXd::Constant(1, 1, 3.0))
        .simulate(static_cast<size_t>(n), false, { 2 }));
    Eigen::VectorXd w = Eigen::VectorXd::LinSpaced(n, 0.0, 1.0);
    w /= w.sum();
    const Eigen::ArrayXd s = (x.col(0) + x.col(1)) / std::sqrt(2.0 + 2.0 * rho);
    const Eigen::ArrayXd d = (x.col(0) - x.col(1)) / std::sqrt(2.0 - 2.0 * rho);
    for (double noise : { 0.0, w.squaredNorm(), 1.0 }) {
      double largest = 0.0;
      for (int radius2 = 0; radius2 <= 100; ++radius2) {
        double sum = 0.0;
        for (int j = -10; j <= 10; ++j) {
          for (int k = -10; k <= 10; ++k) {
            const int t2 = j * j + k * k;
            if (t2 <= radius2) {
              const Eigen::ArrayXd angle = j * s + k * d;
              const double power = std::pow(w.dot(angle.cos().matrix()), 2) +
                                   std::pow(w.dot(angle.sin().matrix()), 2);
              sum += t2 * t2 * (power - 2.0 * noise);
            }
          }
        }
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

TEST(test_tools_stats, relative_curvature_tells_ridges_from_a_gaussian)
{
  const size_t n = 10000;
  for (double rho : { 0.0, 0.5, -0.9 }) {
    const Bicop cop(
      BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, rho));
    EXPECT_NEAR(curvature_of(cop.simulate(n, false, { 7 })), 1.0, 0.1) << rho;
  }

  // a cross of two Gaussian copulas and a parabola with noise
  Eigen::MatrixXd cross =
    Bicop(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.95))
      .simulate(n, false, { 8 });
  cross.col(1).head(n / 2) = 1.0 - cross.col(1).head(n / 2).array();
  EXPECT_GT(curvature_of(cross), 5.0);
  Eigen::MatrixXd parabola = tools_stats::simulate_uniform(n, 2, false, { 7 });
  parabola.col(1) = (parabola.col(0).array() - 0.5).square() +
                    0.02 * tools_stats::qnorm(parabola).col(1).array();
  EXPECT_GT(curvature_of(parabola), 5.0);
}

TEST(test_tools_stats, relative_curvature_is_symmetric)
{
  const Eigen::MatrixXd u =
    Bicop(BicopFamily::clayton, 0, Eigen::MatrixXd::Constant(1, 1, 4.0))
      .simulate(1000, false, { 5 });
  const double curvature = curvature_of(u);
  EXPECT_NEAR(
    curvature_of(u.colwise().reverse()), curvature, 1e-12 * curvature);
  EXPECT_NEAR(
    curvature_of(u.rowwise().reverse()), curvature, 1e-12 * curvature);
  // and so is the density mirrored in one variable
  Eigen::MatrixXd mirrored = u;
  mirrored.col(1) = 1.0 - u.col(1).array();
  EXPECT_NEAR(curvature_of(mirrored), curvature, 1e-9 * curvature);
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
  // weighted ranks are not the ranks, so they are never read off the values
  const Eigen::VectorXd weights =
    0.5 + tools_stats::simulate_uniform(500, 1, false, { 4 }).array();
  const Eigen::MatrixXd unweighted = tools_stats::to_pseudo_obs(
    tools_stats::simulate_uniform(500, 2, false, { 7 }));
  EXPECT_EQ(tools_stats::pair_soft_pseudo_obs(unweighted, weights, 0.0, { 5 }),
            tools_stats::to_pseudo_obs(unweighted, "random", weights, { 5 }));
  // the maximal correlation reads the order off, and weighs it
  const Eigen::MatrixXd halved = 0.5 * unweighted;
  EXPECT_EQ(tools_stats::pairwise_mcor(unweighted, weights),
            tools_stats::pairwise_mcor(halved, weights));

  for (int n : { 1, 2, 11, 500 }) {
    const Eigen::MatrixXd u = tools_stats::simulate_uniform(n, 2, false, { 7 });
    const Eigen::MatrixXd ranked = tools_stats::to_pseudo_obs(u);
    // ranks up to a small error, and in one column only
    const Eigen::MatrixXd close =
      ranked.array() + (u.array() - 0.5) * 0.9 / (n + 1.0);
    Eigen::MatrixXd mixed = ranked;
    mixed.col(1) = u.col(1);
    for (const auto& x : { ranked, u, close, mixed }) {
      EXPECT_EQ(tools_stats::pair_soft_pseudo_obs(x, Eigen::VectorXd(), 0.0),
                ranked)
        << "n = " << n;
    }
    EXPECT_LE((tools_stats::pair_soft_pseudo_obs(
                 1.0 - ranked.array(), Eigen::VectorXd(), 0.0) -
               (1.0 - ranked.array()).matrix())
                .cwiseAbs()
                .maxCoeff(),
              1e-15);
  }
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
  for (double x :
       { 0.0, 1.0, 8.0, 37.0, 38.0, 38.5, 39.0, 100.0, 1e200, inf }) {
    const double expected = 0.3989422804014327 * std::exp(-0.5 * x * x);
    for (Eigen::Index n = 1; n <= 17; ++n) {
      const Eigen::MatrixXd d =
        tools_stats::dnorm(Eigen::MatrixXd::Constant(n, 1, -x));
      EXPECT_LE((d.array() - expected).abs().maxCoeff(),
                1e-14 * expected + smallest)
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

// A coordinate of exactly one and bounds beyond the unit square fall into the
// boundary cells instead of past the end of the covering.
TEST(test_tools_stats, box_covering_handles_the_boundary)
{
  Eigen::MatrixXd u(3, 2);
  u << 1.0, 1.0, 0.0, 0.0, 0.5, 1.0;
  tools_stats::BoxCovering covering(u, 4);

  Eigen::VectorXd lower(2), upper(2);
  lower << 0.9, 0.9;
  upper << 1.0, 1.0;
  EXPECT_EQ(covering.get_box_indices(lower, upper), std::vector<size_t>{ 0 });

  lower << 0.0, 0.0;
  upper << 1.5, 1.5;
  EXPECT_EQ(covering.get_box_indices(lower, upper).size(), 3u);

  covering.swap_sample(1, Eigen::Vector2d(1.0, 0.0));
  lower << 0.9, 0.0;
  upper << 1.0, 0.1;
  EXPECT_EQ(covering.get_box_indices(lower, upper), std::vector<size_t>{ 1 });
}

// The covering finds the samples between the bounds, also after some of them
// have moved.
TEST(test_tools_stats, box_covering_finds_the_samples_between_the_bounds)
{
  const Eigen::Index n = 200;
  Eigen::MatrixXd u = tools_stats::simulate_uniform(n, 2, false, { 1 });
  const Eigen::MatrixXd moved =
    tools_stats::simulate_uniform(n, 2, false, { 2 });
  const Eigen::MatrixXd corners =
    tools_stats::simulate_uniform(n, 4, false, { 3 });
  for (uint16_t n_boxes : std::vector<uint16_t>{ 1, 2, 7, 40 }) {
    Eigen::MatrixXd current = u;
    tools_stats::BoxCovering covering(u, n_boxes);
    for (Eigen::Index i = 0; i < n; ++i) {
      covering.swap_sample(static_cast<size_t>(i), moved.row(i));
      current.row(i) = moved.row(i);

      const Eigen::Vector2d lower(
        corners.row(i).head(2).cwiseMin(corners.row(i).tail(2)));
      const Eigen::Vector2d upper(
        corners.row(i).head(2).cwiseMax(corners.row(i).tail(2)));
      std::vector<size_t> expected;
      for (Eigen::Index k = 0; k < n; ++k) {
        if ((current.row(k).transpose().array() >= lower.array()).all() &&
            (current.row(k).transpose().array() <= upper.array()).all()) {
          expected.push_back(static_cast<size_t>(k));
        }
      }
      auto indices = covering.get_box_indices(lower, upper);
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

namespace {

//! Discretizes both variables to `levels` support points and returns the
//! four-column (u, u^-) layout `find_latent_sample` expects.
Eigen::MatrixXd
discretize_both(const Eigen::MatrixXd& u, double levels = 8.0)
{
  Eigen::MatrixXd out(u.rows(), 4);
  out.col(0) = (u.col(0).array() * levels).ceil() / levels;
  out.col(1) = (u.col(1).array() * levels).ceil() / levels;
  out.col(2) = (u.col(0).array() * levels).floor() / levels;
  out.col(3) = (u.col(1).array() * levels).floor() / levels;
  return out;
}

} // namespace

TEST(test_tools_stats, find_latent_sample)
{
  Eigen::MatrixXd u(4, 4);
  u << 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.1, 0.2, 0.3, 0.4, 0.5,
    0.6, 0.7;

  double bandwidth = 0.1;
  size_t niter = 10;

  Eigen::MatrixXd latent_sample =
    tools_stats::find_latent_sample(u, bandwidth, niter);

  EXPECT_EQ(latent_sample.rows(), u.rows());
  EXPECT_EQ(latent_sample.cols(), 2);

  u.resize(2, 8);
  EXPECT_THROW(tools_stats::find_latent_sample(u, bandwidth, niter),
               std::runtime_error);
}

// The sweep counter has to be as wide as `niter`, or a count above its range
// wraps to zero and the loop never ends.
TEST(test_tools_stats, find_latent_sample_sweeps_more_than_a_short_can_count)
{
  Eigen::MatrixXd u(2, 4);
  u << 0.25, 0.75, 0.0, 0.5, 0.75, 0.25, 0.5, 0.0;

  const size_t niter = 70000;
  EXPECT_EQ(tools_stats::find_latent_sample(u, 0.1, niter).rows(), u.rows());
}

// Every random component is a fixed-seed quasi-random sequence, so the draw is
// reproducible.
TEST(test_tools_stats, find_latent_sample_is_deterministic)
{
  Bicop gauss(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.7));
  const Eigen::MatrixXd u = discretize_both(gauss.simulate(300, false, { 5 }));
  EXPECT_EQ(tools_stats::find_latent_sample(u, 0.2),
            tools_stats::find_latent_sample(u, 0.2));
}

// The draws are indexed by column position, so without a canonical ordering
// the same pair of variables recovers two unrelated latent samples depending
// on which one is passed first -- and a vine reuses pair copulas in either
// orientation.
TEST(test_tools_stats, find_latent_sample_ignores_argument_order)
{
  Bicop gauss(BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, 0.7));
  const Eigen::MatrixXd u = discretize_both(gauss.simulate(300, false, { 5 }));
  Eigen::MatrixXd u_swapped = u;
  u_swapped.col(0).swap(u_swapped.col(1));
  u_swapped.col(2).swap(u_swapped.col(3));

  Eigen::MatrixXd swapped_back =
    tools_stats::find_latent_sample(u_swapped, 0.2);
  swapped_back.col(0).swap(swapped_back.col(1));
  EXPECT_EQ(tools_stats::find_latent_sample(u, 0.2), swapped_back);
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

// the maximal correlation is symmetric in its two variables
TEST(tools_stats, pairwise_mcor_is_symmetric)
{
  for (int seed = 0; seed < 20; ++seed) {
    Eigen::MatrixXd u = tools_stats::simulate_uniform(1000, 2, false, { seed });
    Eigen::MatrixXd swapped(u.rows(), 2);
    swapped << u.col(1), u.col(0);
    EXPECT_EQ(tools_stats::pairwise_mcor(u),
              tools_stats::pairwise_mcor(swapped))
      << "seed = " << seed;
  }
}
}

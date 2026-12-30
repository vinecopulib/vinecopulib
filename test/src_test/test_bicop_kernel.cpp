// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "include/test_utils.hpp"
#include "include/tll_test.hpp"
#include <cmath>
#include <limits>
#include <vinecopulib/bicop/tll.hpp>

namespace test_bicop_kernel {
using namespace test_tll;
using test_utils::all_close;

const double nan = std::numeric_limits<double>::quiet_NaN();
const double infinite = std::numeric_limits<double>::infinity();
const double pi = 3.14159265358979323846;

// Fits to a fixed sample, evaluated at six points. Another order of the
// floating-point operations stays well within the tolerances.
TEST(tll, golden_fits)
{
  const Eigen::MatrixXd u = sample(BicopFamily::gaussian, 0.5, 500, 5);
  Eigen::MatrixXd probe(6, 2);
  Eigen::MatrixXd golden(31, 3);
  // clang-format off
  probe << 0.1, 0.1,  0.25, 0.75,  0.5, 0.5,
           0.75, 0.25,  0.9, 0.9,  0.05, 0.95;
  golden <<
    // constant, linear, quadratic
    33.646302178176597, 35.338917876106457, 31.043428276102699, // npars
    81.051627643486043, 80.353138795438497, 75.313384723775854, // loglik
    1.8553769612696849, 1.8947710514368739, 1.8241530235227985, // pdf
    0.71905394212001572, 0.70208886034128259, 0.70680207401797246,
    1.1132331892502385, 1.1359923885290628, 1.1448736334017708,
    0.78054297920988647, 0.75668809206148624, 0.74421014266803998,
    2.2138469095355662, 2.1899353595944291, 2.1989237914909254,
    0.17841490199757945, 0.15706279174003093, 0.12918557768250744,
    0.21597110731726962, 0.21937464394253284, 0.21435734837302323, // hfunc1
    0.87296582169248538, 0.88168682624462924, 0.88555302119061574,
    0.52241662276416134, 0.52067020533473329, 0.52316485599743112,
    0.14050201701025292, 0.12823260084990906, 0.12763224043316837,
    0.80018066794485276, 0.7946400487074099, 0.77991937307500725,
    0.99546832764556548, 0.99659521934291107, 0.99725177193622017,
    0.043211975341977862, 0.042910951969502037, 0.043015071823776674, // hinv1
    0.60662159169461649, 0.59318021314459446, 0.58943613807336381,
    0.47985820575725441, 0.48180103071066865, 0.47977448787460736,
    0.38099515672202644, 0.39471031533234885, 0.39604440567519045,
    0.94532982307914282, 0.94845460800460724, 0.95393736254219763,
    0.79422062172685381, 0.78715100116201819, 0.77956850165947533,
    0.025335030849993632, 0.026835056324227967, 0.027458525857429944, // cdf
    0.22730443098769512, 0.22942567563579999, 0.23024457089224548,
    0.3241025271408251, 0.32996381701740618, 0.33216333838264811,
    0.2301538967363421, 0.23227560978548162, 0.23226222588736747,
    0.83085985696395981, 0.83275638602598656, 0.83469076530775521,
    0.049794955901721526, 0.049874025004597457, 0.049897694250765887,
    19.071577221024612, 23.502804798341899, 42.17681571174333, // the grid
    2.3967847867826735, 2.4332732657519305, 2.4328295131619182,
    1.1006336264863241, 1.1242500986624777, 1.1385564488216271,
    2.8220613563674504, 2.8331294024995208, 3.1442067402924687,
    0.00018751491907533226, 1.0815613829688912e-05, 4.1152602621228373e-08;
  // clang-format on
  for (int k = 0; k < 3; ++k) {
    const Bicop tll = fit_tll(u, methods[k]);
    const Eigen::MatrixXd grid = tll.get_parameters();
    Eigen::VectorXd values(5);
    values << grid(0), grid(217), grid(435), grid(653), grid(880);
    const auto expected = [&](int from) {
      return golden.col(k).segment(from, 6);
    };
    EXPECT_NEAR(tll.get_npars(), golden(0, k), 1e-8) << methods[k];
    EXPECT_NEAR(tll.get_loglik(), golden(1, k), 1e-8) << methods[k];
    EXPECT_TRUE(all_close(tll.pdf(probe), expected(2), 1e-8, 1e-10));
    EXPECT_TRUE(all_close(tll.hfunc1(probe), expected(8), 1e-8, 1e-10));
    EXPECT_TRUE(all_close(tll.hinv1(probe), expected(14), 1e-8, 1e-8));
    EXPECT_TRUE(all_close(tll.cdf(probe), expected(20), 1e-8, 1e-10));
    EXPECT_TRUE(all_close(values, golden.col(k).tail(5), 1e-8, 1e-10));
  }
}

TEST(tll, the_grid_is_the_parameter)
{
  Bicop tll(BicopFamily::tll);
  const Eigen::MatrixXd ones = tll.get_parameters();
  EXPECT_EQ(ones, Eigen::MatrixXd::Ones(30, 30)); // independence
  EXPECT_ANY_THROW(tll.set_parameters(ones.leftCols(1)));
  EXPECT_ANY_THROW(tll.set_parameters(ones.topRows(1)));
  EXPECT_ANY_THROW(tll.set_parameters(ones.topLeftCorner(2, 2)));
  EXPECT_ANY_THROW(tll.set_parameters(-ones));
  EXPECT_NO_THROW(tll.set_parameters(ones.topLeftCorner(10, 10)));

  // a fit is the same in another object, and after two flips
  const Eigen::MatrixXd u = sample(BicopFamily::gaussian, 0.7, 200, 1);
  tll = Bicop(u, FitControlsBicop({ BicopFamily::tll }));
  EXPECT_EQ(tll.get_family(), BicopFamily::tll);
  EXPECT_NEAR(tll.get_loglik(), tll.loglik(u), 1e-5);
  EXPECT_NEAR(tll.get_tau(), wdm::wdm(u, "tau")(0, 1), 0.05);
  const Eigen::MatrixXd grid = tll.get_parameters();
  const Bicop read(tll.to_json());
  EXPECT_EQ(read.get_parameters(), grid);
  EXPECT_EQ(read.get_npars(), tll.get_npars());
  EXPECT_EQ(read.get_var_types(), tll.get_var_types());
  EXPECT_EQ(Bicop(BicopFamily::tll, 0, grid).pdf(u), tll.pdf(u));
  tll.flip();
  tll.flip();
  EXPECT_EQ(tll.get_parameters(), grid);
}

// Every fit is a copula, however few observations its grid points see:
// positive, with uniform margins, and with conditional distributions that
// invert.
TEST(tll, fits_are_copulas)
{
  const Eigen::MatrixXd x = sample(BicopFamily::gaussian, -0.95, 100, 3);
  const Eigen::VectorXd weights =
    0.1 + tools_stats::simulate_uniform(100, 1, false, { 4 }).array();
  const Eigen::VectorXd levels = Eigen::VectorXd::LinSpaced(101, 0.0, 1.0);
  for (const auto& method : methods) {
    for (double mult : { 1.0, 0.1, 0.01 }) {
      for (int m : { 5, 30 }) {
        for (Bicop tll :
             { fit_tll(x, method, mult, {}, m),
               fit_tll(x, method, mult, weights, m),
               fit_tll(discretize(x, 5, 5), method, mult, {}, m) }) {
          SCOPED_TRACE(testing::Message()
                       << method << ", " << mult << ", " << m << "\n"
                       << tll.str());
          EXPECT_TRUE((std::isfinite)(tll.get_loglik()));
          EXPECT_GE(tll.get_npars(), 1.0);
          EXPECT_LE(tll.get_npars(), 1.3 * 100 + 1e-9);
          const Eigen::MatrixXd grid = tll.get_parameters();
          ASSERT_EQ(grid.rows(), m);
          EXPECT_TRUE(grid.allFinite());
          EXPECT_GT(grid.minCoeff(), 0.0);
          EXPECT_LT(margin_error(grid_points(m), grid), 1e-12);

          tll.set_var_types({ "c", "c" });
          for (double given : { 1e-4, 0.02, 0.3, 0.5, 0.98 }) {
            Eigen::MatrixXd line = Eigen::MatrixXd::Constant(101, 2, given);
            line.col(1) = levels;
            const Eigen::VectorXd h = tll.hfunc1(line);
            // arguments are kept 1e-10 from the ends, where the density is at
            // most the inverse of the grid's smallest weight, 3500
            EXPECT_LT(h(0), 1e-6);
            EXPECT_GT(h(100), 1.0 - 1e-6);
            EXPECT_GE((h.tail(100) - h.head(100)).minCoeff(), 0.0);
            line.col(1) = tll.hinv1(line);
            EXPECT_TRUE(all_close(tll.hfunc1(line).segment(1, 99),
                                  levels.segment(1, 99),
                                  0.0,
                                  1e-9));
          }
        }
      }
    }
  }
}

// Between the grid points the density is linear, so the trapezoid rule is
// exact.
TEST(tll, hfunc1_integrates_the_density)
{
  const Eigen::VectorXd g = grid_points(30);
  for (double rho : { 0.3, 0.9 }) {
    const Bicop tll = fit_tll(sample(BicopFamily::gaussian, rho, 1000, 5));
    for (double given : { 0.1, 0.5, 0.9 }) {
      Eigen::MatrixXd line = Eigen::MatrixXd::Constant(30, 2, given);
      line.col(1) = g;
      const Eigen::VectorXd pdf = tll.pdf(line);
      const Eigen::VectorXd h = tll.hfunc1(line);
      double integral = 0.0;
      for (int k = 1; k < 29; ++k) {
        integral += 0.5 * (pdf(k) + pdf(k - 1)) * (g(k) - g(k - 1));
        EXPECT_NEAR(h(k), integral, 1e-8) << rho << ", " << given << ", " << k;
      }
    }
  }
}

TEST(tll, evaluations_keep_missing_values)
{
  Eigen::MatrixXd u = tools_stats::simulate_uniform(20, 2, false, { 1 });
  const Bicop tll = fit_tll(u); // fewer observations than grid points
  u(0, 0) = nan;
  u(1, 1) = nan;
  for (const Eigen::VectorXd& values : { tll.pdf(u),
                                         tll.cdf(u),
                                         tll.hfunc1(u),
                                         tll.hfunc2(u),
                                         tll.hinv1(u),
                                         tll.hinv2(u) }) {
    EXPECT_TRUE(values.head(2).array().isNaN().all());
    EXPECT_TRUE(values.tail(18).allFinite());
  }
  EXPECT_TRUE((std::isfinite)(tll.loglik(u)));
}

// The pair and its flip are the same fit, bit for bit, or a vine that reuses a
// pair copula would differ from one that fits it again. So is the evaluation.
TEST(tll, swapping_the_variables_transposes_the_fit)
{
  for (int seed = 0; seed < 5; ++seed) {
    const Eigen::MatrixXd u =
      (seed == 0) ? sample(BicopFamily::gaussian, 0.97, 400, 7)
                  : tools_stats::simulate_uniform(400, 2, false, { seed });
    for (const Eigen::MatrixXd& x :
         { u, discretize(u, 12, 0), discretize(u, 12, 9) }) {
      SCOPED_TRACE(testing::Message()
                   << var_types(x)[0] << var_types(x)[1] << ", seed " << seed);
      const Eigen::MatrixXd swapped = swap_pair(x);
      const Bicop tll = fit_tll(x);
      const Bicop other = fit_tll(swapped);
      EXPECT_EQ(other.get_loglik(), tll.get_loglik());
      EXPECT_EQ(other.get_npars(), tll.get_npars());
      Bicop flipped = tll;
      flipped.flip();
      EXPECT_EQ(flipped.get_parameters(), other.get_parameters());
      EXPECT_EQ(flipped.get_var_types(), other.get_var_types());
      EXPECT_TRUE(all_close(flipped.pdf(swapped), tll.pdf(x), 1e-14, 0.0));
      EXPECT_EQ(flipped.cdf(swapped), tll.cdf(x));
      EXPECT_EQ(flipped.hfunc1(swapped), tll.hfunc2(x));
      EXPECT_EQ(flipped.hfunc2(swapped), tll.hfunc1(x));
      EXPECT_EQ(flipped.hinv1(swapped), tll.hinv2(x));
    }
    // without ties, the order of the rows does not matter either
    EXPECT_NEAR(fit_tll(u.colwise().reverse()).get_loglik(),
                fit_tll(u).get_loglik(),
                1e-9);
  }
}

// Lines of the grid far from all observations have next to no mass, and the
// local covariances there are close to singular. Neither may let the last
// digits of the bandwidth decide the fit.
TEST(tll, rounding_does_not_decide_a_fit)
{
  const Eigen::MatrixXd u = sample(BicopFamily::clayton, 8.0, 100, 7, 90);
  for (const auto& method : methods) {
    for (double mult : { 1.0, 0.25, 0.05, 0.01 }) {
      const Bicop tll = fit_tll(u, method, mult);
      for (double change : { -1e-13, 3e-14, 1e-13 }) {
        const Bicop other = fit_tll(u, method, mult * (1.0 + change));
        const std::string where = method + ", " + std::to_string(mult);
        EXPECT_TRUE(
          all_close(other.get_parameters(), tll.get_parameters(), 0.0, 1e-7))
          << where;
        EXPECT_NEAR(other.get_npars(), tll.get_npars(), 1e-7) << where;
        EXPECT_NEAR(other.get_loglik(), tll.get_loglik(), 1e-7) << where;
      }
    }
  }
}

// One observation, or one with all the weight, says nothing about the
// dependence, and neither do observations that no grid point is near. Two or
// more give a finite fit that has mass everywhere.
TEST(tll, small_samples_fall_back_to_independence)
{
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(50, 2, false, { 3 });
  const Eigen::MatrixXd center = Eigen::MatrixXd::Constant(1, 2, 0.5);
  for (const auto& method : methods) {
    for (const Eigen::MatrixXd& x : { u, discretize(u, 4, 4) }) {
      for (const Bicop& tll :
           { fit_tll(x.topRows(1), method),
             fit_tll(x, method, 1.0, Eigen::VectorXd::Unit(50, 7)),
             fit_tll(u, method, 1e-7) }) {
        EXPECT_TRUE(all_close(
          tll.get_parameters(), Eigen::MatrixXd::Ones(30, 30), 0.0, 1e-12))
          << method;
        EXPECT_NEAR(tll.get_loglik(), 0.0, 1e-10) << method;
      }
      for (int n : { 2, 3, 5, 8 }) {
        // also if the weights of all but one are lost to rounding
        const Eigen::VectorXd one = Eigen::VectorXd::Unit(n, 0).cwiseMax(1e-20);
        for (const auto& weights : { Eigen::VectorXd(), one }) {
          Bicop tll = fit_tll(x.topRows(n), method, 1.0, weights);
          EXPECT_TRUE((std::isfinite)(tll.get_npars())) << method << ", " << n;
          EXPECT_TRUE((std::isfinite)(tll.get_loglik())) << method << ", " << n;
          tll.set_var_types({ "c", "c" });
          EXPECT_NEAR(tll.hfunc1(center)(0), 0.5, 0.49) << method << ", " << n;
        }
      }
    }
  }
  EXPECT_NEAR(fit_tll(u, "constant", 1e-7).get_npars(), 1.3 * 50, 1e-10);
}

// Dropped are rows with a missing value or weight; an infinite weight or a sum
// of zero leaves none.
TEST(tll, fits_without_observations_are_errors)
{
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(20, 2, false, { 3 });
  Eigen::VectorXd one_infinite = Eigen::VectorXd::Ones(20);
  one_infinite(4) = infinite;
  for (const Eigen::MatrixXd& x : { u, discretize(u, 4, 4) }) {
    const Eigen::VectorXd zero = Eigen::VectorXd::Zero(20);
    EXPECT_THROW(fit_tll(x, "constant", 1.0, zero), std::runtime_error);
    EXPECT_THROW(fit_tll(x, "constant", 1.0, one_infinite), std::runtime_error);
    EXPECT_THROW(fit_tll(x * nan), std::runtime_error);
  }
}

// The weights are standardized over all rows, and rows can be dropped after
// that. Those left then have a total weight that says nothing.
TEST(tll, weights_of_dropped_rows_do_not_matter)
{
  Eigen::MatrixXd u = sample(BicopFamily::gaussian, 0.8, 200, 3);
  Eigen::VectorXd weights = Eigen::VectorXd::LinSpaced(200, 0.5, 2.0);
  for (const auto& method : methods) {
    const Bicop complete =
      fit_tll(u.topRows(100), method, 1.0, weights.head(100));
    u.col(0).tail(100).setConstant(nan);
    for (double weight : { 0.0, 1.0, 1e12 }) {
      weights.tail(100).setConstant(weight);
      FitControlsBicop controls({ BicopFamily::tll });
      controls.set_nonparametric_method(method);
      controls.set_weights(weights);
      for (const Bicop& tll :
           { fit_tll(u, method, 1.0, weights), Bicop(u, controls) }) {
        EXPECT_TRUE(all_close(
          tll.get_parameters(), complete.get_parameters(), 1e-10, 1e-10))
          << method << ", " << weight;
        EXPECT_NEAR(tll.get_npars(), complete.get_npars(), 1e-9) << method;
        EXPECT_NEAR(tll.get_loglik(), complete.get_loglik(), 1e-9) << method;
      }
    }
  }
}

// Observations on a line leave no local covariance across it.
TEST(tll, perfect_dependence_is_a_ridge)
{
  for (int n : { 10, 100, 1000 }) {
    Eigen::MatrixXd up(n, 2);
    up.col(0) = Eigen::VectorXd::LinSpaced(n, 1.0, n) / (n + 1.0);
    up.col(1) = up.col(0);
    Eigen::MatrixXd down = up;
    down.col(1) = up.col(0).reverse();
    const Bicop ridge = fit_tll(up, "quadratic");
    const double loglik = ridge.get_loglik();
    EXPECT_GT(loglik, fit_tll(up).get_loglik()) << n;
    // the density of a ridge is only bounded by the grid
    EXPECT_LT(loglik, n * std::log(1.0 / 2.8e-4)) << n;
    EXPECT_NEAR(fit_tll(down, "quadratic").get_loglik(), loglik, 1e-6) << n;
    // next to all conditional mass is within two cells of the grid
    Eigen::MatrixXd line = Eigen::MatrixXd::Constant(2, 2, 0.5);
    line.col(1) << 0.5 - 0.14, 0.5 + 0.14;
    EXPECT_TRUE(
      all_close(ridge.hfunc1(line), Eigen::Vector2d(0.0, 1.0), 0.0, 1e-6))
      << n;
  }
}

// Dependence without a trend: a correlation of zero is as good as any.
TEST(tll, fits_an_uncorrelated_sample)
{
  // looks the same after a quarter turn
  Eigen::MatrixXd u(8, 2);
  u << 1, 2, 2, 8, 3, 4, 4, 6, 5, 3, 6, 5, 7, 1, 8, 7;
  u /= 9.0;
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(8);
  weights(0) += 1e-9;
  for (const auto& method : methods) {
    const Eigen::MatrixXd grid = fit_tll(u, method).get_parameters();
    ASSERT_TRUE(grid.allFinite()) << method;
    EXPECT_TRUE(all_close(
      fit_tll(u, method, 1.0, weights).get_parameters(), grid, 1e-6, 1e-6))
      << method;
  }
}

namespace {

class TllParts : public TllBicop
{
public:
  using TllBicop::fit_local_likelihood;
  using TllBicop::multiplicity;
  using TllBicop::select_bandwidth;
  using TllBicop::set_var_types;
};

Eigen::Matrix2d
bandwidth_matrix(double variance, double cor)
{
  return variance * (Eigen::Matrix2d() << 1.0, cor, cor, 1.0).finished();
}

//! The closed form of the local likelihood fit at one point. `d` holds the
//! observations as differences from it, `w` their weights.
struct ClosedForm
{
  double density, influence;
  double kernel;     //!< sum of the kernel, one at zero
  double covariance; //!< determinant of the local covariance

  ClosedForm(const Eigen::MatrixXd& d,
             const Eigen::VectorXd& w,
             const Eigen::Matrix2d& B,
             const std::string& method)
  {
    const Eigen::Matrix2d root = B.llt().matrixL();
    const Eigen::MatrixXd v = d * root.inverse().transpose();
    const Eigen::VectorXd k = (-0.5 * v.rowwise().squaredNorm()).array().exp();
    const double mass = w.dot(k);
    const Eigen::VectorXd share = w.cwiseProduct(k) / mass;
    const Eigen::Vector2d mu = v.transpose() * share;
    Eigen::Matrix2d S = Eigen::Matrix2d::Identity();
    if (method == "quadratic") {
      S = v.transpose() * share.asDiagonal() * v - mu * mu.transpose();
      S.diagonal().array() += std::sqrt(std::numeric_limits<double>::epsilon());
    }
    kernel = k.sum();
    covariance = S.determinant();
    density = mass / (static_cast<double>(d.rows()) * 2.0 * pi *
                      root.determinant() * std::sqrt(covariance));
    influence = 1.0 / kernel;
    if (method != "constant") {
      const double t = mu.dot(S.inverse() * mu);
      density *= std::exp(-0.5 * t);
      influence *= (method == "linear") ? 1.0 + t : 2.0 + 0.5 * t * t;
    }
  }
};

} // namespace

// The closed form is the exponential of the first coefficient of the polynomial
// that maximizes the local likelihood, here found by Newton's method, with
// integrals by the trapezoid rule.
TEST(tll, the_closed_form_maximizes_the_local_likelihood)
{
  const Eigen::MatrixXd z =
    tools_stats::qnorm(sample(BicopFamily::gaussian, 0.6, 200, 3));
  const Eigen::VectorXd weights =
    1.0 + tools_stats::simulate_uniform(200, 1, false, { 4 }).array();
  const Eigen::Matrix2d B = bandwidth_matrix(0.3, 0.6);
  const Eigen::Matrix2d root = B.llt().matrixL();

  // nodes and weights of the normal distribution with covariance B
  const Eigen::VectorXd line = Eigen::VectorXd::LinSpaced(81, -10.0, 10.0);
  Eigen::MatrixXd nodes(81 * 81, 2);
  for (Eigen::Index i = 0; i < 81; ++i) {
    nodes.col(0).segment(81 * i, 81).setConstant(line(i));
    nodes.col(1).segment(81 * i, 81) = line;
  }
  const Eigen::VectorXd mass =
    0.25 * 0.25 / (2.0 * pi) *
    (-0.5 * nodes.rowwise().squaredNorm()).array().exp();
  nodes *= root.transpose();

  for (int m : { 0, 1, 2 }) {
    const int p = std::vector<int>{ 1, 3, 6 }[m];
    const auto basis = [p](const Eigen::MatrixXd& v) {
      Eigen::MatrixXd a(v.rows(), 6);
      a << Eigen::VectorXd::Ones(v.rows()), v, 0.5 * v.col(0).cwiseAbs2(),
        v.rowwise().prod(), 0.5 * v.col(1).cwiseAbs2();
      return Eigen::MatrixXd(a.leftCols(p));
    };
    const Eigen::MatrixXd A = basis(nodes);
    for (const Eigen::RowVector2d& x : { Eigen::RowVector2d(0.5, -0.5),
                                         Eigen::RowVector2d(1.5, 1.0),
                                         Eigen::RowVector2d(-1.0, 1.0) }) {
      for (const auto& w : { Eigen::VectorXd::Ones(200).eval(), weights }) {
        const Eigen::MatrixXd d = z.rowwise() - x;
        const double kernel0 = 1.0 / (2.0 * pi * root.determinant());
        const Eigen::VectorXd kw =
          kernel0 / 200.0 *
          (-0.5 * (d * B.inverse()).cwiseProduct(d).rowwise().sum())
            .array()
            .exp() *
          w.array();
        Eigen::VectorXd moments = basis(d).transpose() * kw;
        if (p == 6) {
          // every observation is a normal distribution of covariance `eps * B`
          const double eps = std::sqrt(std::numeric_limits<double>::epsilon());
          moments.tail(3) +=
            eps * kw.sum() *
            Eigen::Vector3d(0.5 * B(0, 0), B(0, 1), 0.5 * B(1, 1));
        }
        Eigen::VectorXd a = Eigen::VectorXd::Unit(p, 0) * std::log(moments(0));
        Eigen::MatrixXd M;
        for (int step = 0; step < 50; ++step) {
          const Eigen::VectorXd e = mass.array() * (A * a).array().exp();
          M = A.transpose() * e.asDiagonal() * A;
          a += M.ldlt().solve(moments - A.transpose() * e);
        }
        const ClosedForm fit(d, w, B, methods[m]);
        EXPECT_NEAR(fit.density / std::exp(a(0)), 1.0, 1e-9) << methods[m];
        if (w(0) == 1.0) {
          const double influence = kernel0 / 200.0 * M.inverse()(0, 0);
          EXPECT_NEAR(fit.influence / influence, 1.0, 1e-9) << methods[m];
        }
      }
    }
  }
}

// The sums at the nodes leave out observations further than ten bandwidths
// away, and run over tiles and batches of the others.
TEST(tll, local_likelihood_is_the_closed_form)
{
  const Eigen::MatrixXd z =
    tools_stats::qnorm(sample(BicopFamily::gaussian, 0.8, 1500, 3));
  const Eigen::VectorXd weights =
    0.5 + tools_stats::simulate_uniform(1500, 1, false, { 4 }).array();
  const Eigen::VectorXd nodes = Eigen::VectorXd::LinSpaced(10, -3.25, 3.25);
  // from a kernel that spans the grid to one that falls by `exp(-400)` from a
  // node to the next
  for (const auto& [variance, cor] : { std::pair(4.0, 0.0),
                                       std::pair(0.5, -0.95),
                                       std::pair(0.05, 0.8),
                                       std::pair(0.005, -0.95),
                                       std::pair(0.0003, 0.95) }) {
    const Eigen::Matrix2d B = bandwidth_matrix(variance, cor);
    for (const auto& method : methods) {
      for (const auto& w : { Eigen::VectorXd(), weights }) {
        SCOPED_TRACE(testing::Message() << method << ", " << w.size()
                                        << " weights, variance " << variance);
        const auto [density, influence] =
          TllParts().fit_local_likelihood(nodes, z, B, method, w);
        EXPECT_TRUE(density.allFinite());
        EXPECT_GE(density.minCoeff(), 0.0);
        int compared = 0;
        for (int k = 0; k < 100; ++k) {
          const Eigen::RowVector2d x(nodes(k % 10), nodes(k / 10));
          const ClosedForm fit(z.rowwise() - x,
                               (w.size() > 0) ? w : Eigen::VectorXd::Ones(1500),
                               B,
                               method);
          // where the sums are complete, the covariance is resolved, and the
          // exponent does not multiply rounding errors
          if ((fit.kernel > 1e-10) && (fit.covariance > 1e-3) &&
              (fit.density > 1e-20)) {
            EXPECT_NEAR(density(k), fit.density, 1e-9 * fit.density) << x;
            EXPECT_NEAR(influence(k), fit.influence, 1e-9 * fit.influence) << x;
            ++compared;
          }
        }
        if (variance > 0.01) {
          EXPECT_GT(compared, 15);
        }
      }
    }
  }
}

// Observations close to a line have a local covariance with a small
// determinant, and it still tells the influence.
TEST(tll, the_influence_is_accurate_close_to_a_line)
{
  const Eigen::MatrixXd z =
    tools_stats::qnorm(tools_stats::simulate_uniform(300, 2, false, { 6 }));
  const Eigen::Matrix2d B = bandwidth_matrix(0.3, 0.6);
  const Eigen::VectorXd nodes = Eigen::VectorXd::LinSpaced(7, -1.5, 1.5);
  for (double distance : { 1e-2, 1e-3 }) {
    Eigen::MatrixXd data = z;
    data.col(1) = 0.8 * z.col(0) + distance * z.col(1);
    const Eigen::MatrixXd influence =
      TllParts().fit_local_likelihood(nodes, data, B, "quadratic", {}).second;
    for (int k = 0; k < 49; ++k) {
      const Eigen::RowVector2d x(nodes(k % 7), nodes(k / 7));
      const ClosedForm fit(
        data.rowwise() - x, Eigen::VectorXd::Ones(300), B, "quadratic");
      EXPECT_NEAR(influence(k) / fit.influence, 1.0, 1e-6) << distance;
    }
  }
}

namespace {

//! The variance of the bandwidth. Knowing the order of the first variable only
//! saves time.
double
bandwidth(const Eigen::MatrixXd& u,
          const Eigen::VectorXd& weights = Eigen::VectorXd(),
          const std::string& method = "constant",
          const std::vector<std::string>& types = { "c", "c" })
{
  TllParts tll;
  tll.set_var_types(types);
  const Eigen::MatrixXd z = tools_stats::qnorm(u);
  const Eigen::Matrix2d B = tll.select_bandwidth(z, method, weights, u);
  const auto order = tools_stats::order_from_ranks(
    tools_stats::pair_soft_pseudo_obs(u, {}, 0.0).col(0));
  EXPECT_EQ(static_cast<Eigen::Index>(order.size()), u.rows());
  EXPECT_TRUE(all_close(
    tll.select_bandwidth(z, method, weights, u, order), B, 1e-14, 0.0));
  EXPECT_NEAR(B(0, 0), B(1, 1), 1e-15);
  EXPECT_LE(std::fabs(B(0, 1)), 0.951 * B(0, 0));
  return B(0, 0);
}

double
effective_size(const Eigen::VectorXd& weights)
{
  return std::pow(weights.sum(), 2) / weights.squaredNorm();
}

} // namespace

// The largest bandwidth is that of a Gaussian density, and the more a density
// is curved, the smaller the bandwidth gets.
TEST(tll, the_bandwidth_follows_the_curvature)
{
  const Eigen::VectorXd shares = Eigen::VectorXd::Constant(2000, 1.0 / 2000);
  const Eigen::MatrixXd x =
    tools_stats::simulate_uniform(2000, 2, false, { 7 });
  const double size = std::cbrt(2000.0);
  EXPECT_NEAR(size * bandwidth(x), 1.15, 0.05);
  // its shape follows the correlation, short of singular
  for (double rho : { 0.5, -0.999 }) {
    const Eigen::MatrixXd u = sample(BicopFamily::gaussian, rho, 1000, 1);
    const Eigen::MatrixXd z = tools_stats::qnorm(u);
    const Eigen::Matrix2d B = TllParts().select_bandwidth(z, "linear", {}, u);
    const double cor = wdm::wdm(z, "cor")(0, 1);
    EXPECT_NEAR(B(0, 1) / B(0, 0), std::max(cor, -0.95), 1e-12) << rho;
  }

  double previous = 1.15;
  for (double sd : { 0.1, 0.03, 0.01 }) { // parabolas
    Eigen::MatrixXd u = x;
    u.col(1) = (x.col(0).array() - 0.5).square() +
               sd * tools_stats::qnorm(x).col(1).array();
    u = tools_stats::to_pseudo_obs(u);
    const Eigen::MatrixXd z = tools_stats::qnorm(u);
    const double curvature = tools_stats::relative_curvature(
      z, wdm::wdm(z, "cor")(0, 1), shares, 1.0 / 2000);
    const double current = size * bandwidth(u);
    EXPECT_NEAR(current, 1.15 / std::cbrt(curvature), 1e-12) << sd;
    EXPECT_LT(current, 0.8 * previous) << sd;
    previous = current;
  }
}

// Weights leave fewer effective observations than there are rows.
TEST(tll, the_bandwidth_uses_the_effective_sample_size)
{
  // independent, and the curvature below that of a Gaussian
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(400, 2, false, { 4 });
  Eigen::VectorXd half = Eigen::VectorXd::Ones(400);
  half.tail(200).setZero();
  const Eigen::VectorXd uneven =
    Eigen::VectorXd::LinSpaced(400, 0.0, 1.0).array().pow(3);
  const double ratio = 400.0 / effective_size(uneven);
  ASSERT_GT(ratio, 2.0);
  for (const auto& method : methods) {
    EXPECT_NEAR(
      bandwidth(u, half, method), bandwidth(u.topRows(200), {}, method), 1e-12)
      << method;
    EXPECT_NEAR(bandwidth(u, uneven, method) / bandwidth(u, {}, method),
                std::pow(ratio, (method == "quadratic") ? 0.2 : 1.0 / 3.0),
                1e-12)
      << method;
  }
}

// Rows that repeat each other are one draw with their total weight. Taken for
// several, they would look like clusters.
TEST(tll, repeated_rows_do_not_collapse_the_bandwidth)
{
  const Eigen::MatrixXd u = sample(BicopFamily::gaussian, 0.5, 300, 3);
  // the weights of a bootstrap sample, and rows as often as these say
  Eigen::VectorXd counts(300);
  std::vector<Eigen::Index> rows;
  for (Eigen::Index i = 0; i < 300; ++i) {
    counts(i) = static_cast<double>((i * i) % 5);
    rows.insert(rows.end(), static_cast<size_t>(counts(i)), i);
  }
  const Eigen::MatrixXd repeated = u(rows, { 0, 1 });
  const auto n = static_cast<double>(rows.size());
  const double factor = std::cbrt(effective_size(counts));
  const double weighted = factor * bandwidth(u, counts);
  EXPECT_GT(weighted, 0.9);
  EXPECT_NEAR(std::cbrt(n) * bandwidth(repeated), weighted, 1e-12);
  // so they are next to a discrete variable, but between two, ties are natural
  const auto typed = [&](const std::string& type) {
    return std::cbrt(n) * bandwidth(repeated, {}, "constant", { "d", type });
  };
  EXPECT_NEAR(typed("c"), weighted, 1e-12);
  EXPECT_LT(typed("d"), 0.5 * weighted);

  // a fit breaks ties, but looks for copies in the values as recorded
  const Eigen::MatrixXd probe =
    tools_stats::simulate_uniform(1000, 2, false, { 1 });
  const Eigen::VectorXd diff =
    fit_tll(repeated).pdf(probe) -
    fit_tll(u, "constant", factor / std::cbrt(n), counts).pdf(probe);
  EXPECT_LT(diff.cwiseAbs().mean(), 0.05);

  // one row that makes up a twentieth of the sample
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(300);
  weights(5) = 300.0 / 19.0;
  EXPECT_GT(std::cbrt(effective_size(weights)) * bandwidth(u, weights), 1.0);
}

// Copies that move apart become draws of their own, but not at once.
TEST(tll, near_copies_count_by_their_distance)
{
  const double scale = tools_stats::default_soft_scale();
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(300, 2, false, { 3 });
  const Eigen::VectorXd weights = u.col(0);
  for (int distinct : { 300, 100, 5, 1 }) {
    Eigen::MatrixXd x(300, 2); // up to three units of the scale apart
    for (int i = 0; i < 300; ++i) {
      x.row(i) = u.row(i % distinct) + 3.0 * scale * u.row(i);
    }
    Eigen::VectorXd expected(300);
    for (int i = 0; i < 300; ++i) {
      const Eigen::VectorXd d = (x.rowwise() - x.row(i)).rowwise().norm();
      expected(i) =
        weights.dot((-0.5 * (d / scale).array().square()).exp().matrix());
    }
    const auto order = tools_stats::order_from_ranks(
      tools_stats::to_pseudo_obs(x, "random").col(0));
    ASSERT_EQ(order.size(), 300u);
    for (const auto& known : { std::vector<size_t>(), order }) {
      EXPECT_TRUE(all_close(
        TllParts::multiplicity(x, weights, known), expected, 1e-7, 0.0))
        << distinct;
    }
  }
}

TEST(tll, the_bandwidth_of_small_samples_is_positive)
{
  for (int n = 2; n <= 12; ++n) {
    for (int seed = 1; seed <= 10; ++seed) {
      const Eigen::MatrixXd raw =
        tools_stats::simulate_uniform(n, 2, false, { seed });
      const Eigen::VectorXd weights =
        tools_stats::simulate_uniform(n, 1, false, { seed, 1 });
      // the ranks of the others are the same after rounding
      const Eigen::VectorXd one = Eigen::VectorXd::Unit(n, 0).cwiseMax(1e-20);
      for (double levels : { 1.0, 2.0, 5.0, 1e9 }) { // the fewer, the more ties
        const Eigen::MatrixXd x = (levels * raw).array().ceil();
        for (const auto& w : { Eigen::VectorXd(), weights, one }) {
          const Eigen::MatrixXd u =
            tools_stats::pair_soft_pseudo_obs(x, w, 0.0);
          for (const std::string type : { "c", "d" }) {
            const double size = (w.size() > 0) ? effective_size(w) : n;
            const double factor =
              std::cbrt(size) * bandwidth(u, w, "constant", { type, type });
            EXPECT_GT(factor, 0.0) << n << ", " << seed << ", " << levels;
            EXPECT_LE(factor, 1.15 + 1e-12)
              << n << ", " << seed << ", " << levels;
          }
        }
      }
    }
  }
}
} // namespace test_bicop_kernel

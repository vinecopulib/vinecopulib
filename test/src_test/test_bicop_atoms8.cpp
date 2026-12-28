// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "include/test_utils.hpp"
#include "gtest/gtest.h"
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <vinecopulib.hpp>

namespace test_bicop_atoms8 {
using namespace vinecopulib;
using test_utils::all_close;

namespace {

constexpr int n_poly = 44;
constexpr int n_pars = 52;

double
normal_cdf(double z)
{
  return 0.5 * std::erfc(-z / std::sqrt(2.0));
}

//! The shapes at one point, from their definitions: products of orthonormal
//! Hermite polynomials, then the Clayton(2) and the Gumbel(2) log-density in
//! four reflections, not standardized.
Eigen::VectorXd
raw_shapes(double z1, double z2)
{
  z1 = std::min(std::max(z1, -3.5), 3.5);
  z2 = std::min(std::max(z2, -3.5), 3.5);
  auto hermite = [](double z) {
    std::vector<double> h = { 1.0, z };
    for (int k = 1; k < 8; ++k) {
      h.push_back((z * h[k] - std::sqrt(k) * h[k - 1]) / std::sqrt(k + 1));
    }
    return h;
  };
  const auto h1 = hermite(z1);
  const auto h2 = hermite(z2);
  Eigen::VectorXd out(n_pars);
  int p = 0;
  for (int j = 0; j <= 8; ++j) {
    for (int k = 0; j + k <= 8; ++k) {
      if (j + k > 0) {
        out(p++) = h1[j] * h2[k];
      }
    }
  }
  const double sides[4][2] = {
    { 1.0, 1.0 }, { -1.0, -1.0 }, { 1.0, -1.0 }, { -1.0, 1.0 }
  };
  for (int r = 0; r < 4; ++r) {
    const double u = normal_cdf(sides[r][0] * z1);
    const double v = normal_cdf(sides[r][1] * z2);
    out(n_poly + r) = std::log(3.0) - 3.0 * std::log(u * v) -
                      2.5 * std::log(1.0 / (u * u) + 1.0 / (v * v) - 1.0);
    const double x = -std::log(u), y = -std::log(v);
    const double a = std::sqrt(x * x + y * y);
    out(n_poly + 4 + r) =
      -a + x + y + std::log(x * y) - 3.0 * std::log(a) + std::log1p(a);
  }
  return out;
}

//! A dense quadrature rule on the normal scale, with the shapes at its nodes.
struct Reference
{
  Eigen::MatrixXd shapes; // one row per pair of nodes, standardized
  Eigen::VectorXd weights;
  Eigen::VectorXd shift, scale;

  Reference()
  {
    // five Gauss-Legendre nodes on each of 30 panels, and the two tails
    const double x[5] = { -0.9061798459386640,
                          -0.5384693101056831,
                          0.0,
                          0.5384693101056831,
                          0.9061798459386640 };
    const double w[5] = { 0.2369268850561891,
                          0.4786286704993665,
                          0.5688888888888889,
                          0.4786286704993665,
                          0.2369268850561891 };
    std::vector<double> z = { -3.5, 3.5 };
    std::vector<double> mass = { normal_cdf(-3.5), normal_cdf(-3.5) };
    const int panels = 30;
    const double half = 3.5 / panels;
    for (int i = 0; i < panels; ++i) {
      for (int q = 0; q < 5; ++q) {
        z.push_back(-3.5 + half * (2 * i + 1 + x[q]));
        mass.push_back(half * w[q] * std::exp(-0.5 * z.back() * z.back()) /
                       std::sqrt(2.0 * std::acos(-1.0)));
      }
    }
    const auto m = static_cast<Eigen::Index>(z.size());
    shapes.resize(m * m, n_pars);
    weights.resize(m * m);
    for (Eigen::Index a = 0; a < m; ++a) {
      for (Eigen::Index b = 0; b < m; ++b) {
        shapes.row(a * m + b) = raw_shapes(z[a], z[b]);
        weights(a * m + b) = mass[a] * mass[b];
      }
    }
    shift = Eigen::VectorXd::Zero(n_pars);
    scale = Eigen::VectorXd::Ones(n_pars);
    for (int p = n_poly; p < n_pars; ++p) {
      shift(p) = weights.dot(shapes.col(p));
      shapes.col(p).array() -= shift(p);
      scale(p) = std::sqrt(weights.dot(shapes.col(p).cwiseAbs2()));
      shapes.col(p) /= scale(p);
    }
  }

  Eigen::VectorXd at(double u, double v) const
  {
    Eigen::MatrixXd point(1, 2);
    point << u, v;
    const Eigen::MatrixXd z = tools_stats::qnorm(point);
    return (raw_shapes(z(0), z(1)) - shift).cwiseQuotient(scale);
  }

  Eigen::VectorXd model_means(const Eigen::VectorXd& theta) const
  {
    const Eigen::VectorXd logs = shapes * theta;
    Eigen::VectorXd prob =
      (logs.array() - logs.maxCoeff()).exp() * weights.array();
    prob /= prob.sum();
    return shapes.transpose() * prob;
  }
};

const Reference&
reference()
{
  static const Reference ref;
  return ref;
}

//! coefficients of the penalty
Eigen::VectorXd
penalty(double n, double mult = 1.0)
{
  Eigen::VectorXd out = Eigen::VectorXd::Ones(n_pars);
  int p = 0;
  for (int j = 0; j <= 8; ++j) {
    for (int k = 0; j + k <= 8; ++k) {
      if (j + k > 0) {
        out(p++) = std::pow(j + k, 3);
      }
    }
  }
  return out * 3.0 * mult / n;
}

struct Truth
{
  std::string label;
  Bicop bicop;
};

std::vector<Truth>
truths()
{
  auto one = [](double p) { return Eigen::MatrixXd::Constant(1, 1, p); };
  Eigen::MatrixXd student(2, 1);
  student << -0.5, 4.0;
  return { { "independence", Bicop() },
           { "Gaussian(0.5)", Bicop(BicopFamily::gaussian, 0, one(0.5)) },
           { "Gaussian(-0.97)", Bicop(BicopFamily::gaussian, 0, one(-0.97)) },
           { "Student(-0.5, 4)", Bicop(BicopFamily::student, 0, student) },
           { "Clayton(3)", Bicop(BicopFamily::clayton, 0, one(3.0)) },
           { "Clayton(10)", Bicop(BicopFamily::clayton, 0, one(10.0)) },
           { "Gumbel(2), 90", Bicop(BicopFamily::gumbel, 90, one(2.0)) } };
}

Bicop
fit_atoms8(const Eigen::MatrixXd& u,
           const std::vector<std::string>& var_types = { "c", "c" },
           const FitControlsBicop& controls = FitControlsBicop())
{
  Bicop bicop(BicopFamily::atoms8);
  bicop.set_var_types(var_types);
  bicop.fit(u, controls);
  return bicop;
}

//! cuts margins into equally likely levels; `0` leaves one continuous
Eigen::MatrixXd
discretize(const Eigen::MatrixXd& u, int levels1, int levels2)
{
  Eigen::MatrixXd out(u.rows(), 4);
  const int levels[2] = { levels1, levels2 };
  for (int v = 0; v < 2; ++v) {
    if (levels[v] == 0) {
      out.col(v) = u.col(v);
      out.col(2 + v) = u.col(v);
    } else {
      out.col(v) = (u.col(v) * levels[v]).array().ceil() / levels[v];
      out.col(2 + v) = out.col(v).array() - 1.0 / levels[v];
    }
  }
  return out;
}

//! points spread over the unit square, corners included
Eigen::MatrixXd
probe_points()
{
  const std::vector<double> x = { 1e-9, 1e-4, 0.01, 0.2,
                                  0.5,  0.83, 0.99, 1 - 1e-6 };
  Eigen::MatrixXd points(64, 2);
  for (int i = 0; i < 64; ++i) {
    points.row(i) << x[static_cast<size_t>(i / 8)],
      x[static_cast<size_t>(i % 8)];
  }
  return points;
}

} // namespace

// The estimate maximizes the penalized likelihood: the shapes have the same
// means under the model as in the sample, up to the pull of the penalty. The
// strongly dependent pairs need the finer quadrature rules.
TEST(bicop_atoms8, fit_solves_the_likelihood_equations)
{
  for (const auto& truth : truths()) {
    for (size_t n : { 50, 2000 }) {
      const Eigen::MatrixXd u = truth.bicop.simulate(n, false, { 5 });
      const Eigen::VectorXd theta = fit_atoms8(u).get_parameters();
      ASSERT_EQ(theta.size(), n_pars);
      Eigen::VectorXd observed = Eigen::VectorXd::Zero(n_pars);
      for (Eigen::Index i = 0; i < u.rows(); ++i) {
        observed += reference().at(u(i, 0), u(i, 1)) / static_cast<double>(n);
      }
      const Eigen::VectorXd gradient =
        reference().model_means(theta) - observed +
        2.0 * penalty(static_cast<double>(n)).cwiseProduct(theta);
      EXPECT_LT(gradient.cwiseAbs().maxCoeff(), 2e-5)
        << truth.label << ", n = " << n;
    }
  }
}

// The density is the exponential family up to a function of each argument, so
// the two have the same log odds ratios.
TEST(bicop_atoms8, density_has_the_odds_ratios_of_the_shapes)
{
  Eigen::VectorXd theta = Eigen::VectorXd::Zero(n_pars);
  theta(0) = 0.3;           // H_0 H_1, absorbed by the margins
  theta(9) = 0.4;           // H_1 H_1
  theta(10) = -0.1;         // H_1 H_2
  theta(n_poly) = 0.2;      // Clayton
  theta(n_poly + 6) = 0.15; // Gumbel at (u, 1 - v)
  const Bicop bicop(BicopFamily::atoms8, 0, theta);
  const std::vector<double> x = { 1e-3, 0.05, 0.3, 0.5, 0.7, 0.95, 0.999 };
  for (double u1 : x) {
    for (double u2 : x) {
      if (u2 <= u1) {
        continue;
      }
      Eigen::MatrixXd corners(4, 2);
      corners << u1, u1, u2, u2, u1, u2, u2, u1;
      const Eigen::ArrayXd logs = bicop.pdf(corners).array().log();
      const double expected =
        theta.dot(reference().at(u1, u1) + reference().at(u2, u2) -
                  reference().at(u1, u2) - reference().at(u2, u1));
      // the grid resolves the density to about one percent in the corners
      EXPECT_NEAR(logs(0) + logs(1) - logs(2) - logs(3),
                  expected,
                  0.02 * std::max(std::fabs(expected), 1.0))
        << u1 << ", " << u2;
    }
  }
}

TEST(bicop_atoms8, evaluation_is_consistent)
{
  for (const auto& truth : truths()) {
    const Bicop bicop = fit_atoms8(truth.bicop.simulate(1000, false, { 5 }));
    // on a fine grid of midpoints, the density integrates to one along every
    // line and to the h-functions and the distribution function in between
    const Eigen::Index m = 4000;
    const Eigen::VectorXd mid =
      (Eigen::VectorXd::LinSpaced(m, 0.0, static_cast<double>(m - 1)).array() +
       0.5) /
      static_cast<double>(m);
    for (double u : { 0.004, 0.3, 0.9 }) {
      Eigen::MatrixXd line(m, 2);
      line.col(0).setConstant(u);
      line.col(1) = mid;
      const Eigen::VectorXd pdf1 = bicop.pdf(line);
      const Eigen::VectorXd h2 = bicop.hfunc2(line);
      EXPECT_NEAR(pdf1.mean(), 1.0, 2e-3) << truth.label << ", " << u;
      Eigen::MatrixXd point(1, 2);
      point << u, 0.25;
      EXPECT_NEAR(bicop.hfunc1(point)(0), pdf1.head(m / 4).sum() / m, 2e-3)
        << truth.label << ", " << u;
      EXPECT_NEAR(bicop.cdf(point)(0), h2.head(m / 4).sum() / m, 2e-4)
        << truth.label << ", " << u;
    }

    const auto u = tools_stats::simulate_uniform(500, 2, false, { 3 });
    Eigen::MatrixXd v = u;
    v.col(1) = bicop.hinv1(u);
    EXPECT_TRUE(all_close(bicop.hfunc1(v), u.col(1), 1e-10, 1e-10))
      << truth.label;
    v = u;
    v.col(0) = bicop.hinv2(u);
    EXPECT_TRUE(all_close(bicop.hfunc2(v), u.col(0), 1e-10, 1e-10))
      << truth.label;

    const Eigen::MatrixXd probe = probe_points();
    for (const Eigen::VectorXd& values :
         { bicop.pdf(probe), bicop.cdf(probe), bicop.hfunc1(probe) }) {
      EXPECT_TRUE(values.allFinite()) << truth.label;
      EXPECT_GE(values.minCoeff(), 0.0) << truth.label;
    }
  }
}

// How close a fit gets, against the nonparametric alternative.
TEST(bicop_atoms8, fit_is_accurate)
{
  for (const auto& truth : truths()) {
    const Eigen::MatrixXd u = truth.bicop.simulate(10000, false, { 5 });
    const Eigen::MatrixXd fresh = truth.bicop.simulate(20000, false, { 6 });
    const Bicop bicop = fit_atoms8(u);
    const double divergence =
      (truth.bicop.pdf(fresh).array().log() - bicop.pdf(fresh).array().log())
        .mean();
    const bool strong = std::fabs(truth.bicop.get_tau()) > 0.8;
    EXPECT_LT(divergence, strong ? 0.06 : 0.004) << truth.label;
    EXPECT_NEAR(bicop.get_tau(), truth.bicop.get_tau(), 0.03) << truth.label;
    EXPECT_NEAR(bicop.get_loglik(), bicop.loglik(u), 1e-8) << truth.label;
    EXPECT_GT(bicop.get_npars(), 1.0) << truth.label;
    EXPECT_LT(bicop.get_npars(), 36.0) << truth.label;
  }
}

// A pair and its flip are the same fit, and a grid is the same function of the
// parameters however they were reached.
TEST(bicop_atoms8, arguments_can_be_swapped)
{
  const Bicop truth(
    BicopFamily::tawn, 90, (Eigen::MatrixXd(3, 1) << 0.4, 0.9, 3.0).finished());
  const Eigen::MatrixXd u = truth.simulate(500, false, { 5 });
  const Eigen::MatrixXd probe = probe_points();
  const Bicop bicop = fit_atoms8(u);

  Bicop flipped = bicop;
  flipped.flip();
  const Eigen::MatrixXd swapped = tools_eigen::swap_cols(probe);
  EXPECT_TRUE(all_close(flipped.pdf(swapped), bicop.pdf(probe), 1e-13, 1e-13));
  EXPECT_TRUE(
    all_close(flipped.hfunc2(swapped), bicop.hfunc1(probe), 1e-13, 1e-13));

  const Bicop refit = fit_atoms8(tools_eigen::swap_cols(u));
  EXPECT_EQ(refit.get_parameters(), flipped.get_parameters());
  EXPECT_EQ(refit.pdf(probe), flipped.pdf(probe));
  EXPECT_EQ(refit.get_npars(), bicop.get_npars());

  const Bicop rebuilt(BicopFamily::atoms8, 0, flipped.get_parameters());
  EXPECT_EQ(rebuilt.pdf(probe), flipped.pdf(probe));

  flipped.flip();
  EXPECT_EQ(flipped.get_parameters(), bicop.get_parameters());
}

TEST(bicop_atoms8, copies_and_files_hold_the_same_copula)
{
  const Bicop truth(
    BicopFamily::gumbel, 0, Eigen::MatrixXd::Constant(1, 1, 2.0));
  const Eigen::MatrixXd probe = probe_points();
  const Bicop bicop = fit_atoms8(truth.simulate(500, false, { 5 }));
  const Bicop loaded(bicop.to_json());
  Bicop copy = bicop;
  for (const Bicop& other : { loaded, copy }) {
    EXPECT_EQ(other.get_family(), BicopFamily::atoms8);
    EXPECT_EQ(other.get_parameters(), bicop.get_parameters());
    EXPECT_EQ(other.get_npars(), bicop.get_npars());
    EXPECT_EQ(other.get_loglik(), bicop.get_loglik());
    EXPECT_EQ(other.pdf(probe), bicop.pdf(probe));
  }
  copy.set_parameters(Eigen::MatrixXd::Zero(n_pars, 1));
  EXPECT_EQ(bicop.pdf(probe), loaded.pdf(probe));
  EXPECT_TRUE(
    all_close(copy.pdf(probe), Eigen::VectorXd::Ones(64), 1e-12, 1e-12));
}

TEST(bicop_atoms8, checks_its_parameters)
{
  Bicop bicop(BicopFamily::atoms8);
  EXPECT_EQ(bicop.get_parameters(), Eigen::MatrixXd::Zero(n_pars, 1));
  EXPECT_ANY_THROW(bicop.set_parameters(Eigen::MatrixXd::Zero(1, n_pars)));
  EXPECT_ANY_THROW(bicop.set_parameters(Eigen::MatrixXd::Zero(51, 1)));
  Eigen::MatrixXd parameters = Eigen::MatrixXd::Zero(n_pars, 1);
  parameters(3) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_ANY_THROW(bicop.set_parameters(parameters));
  EXPECT_ANY_THROW(Bicop(BicopFamily::atoms8, 90));
  EXPECT_ANY_THROW(bicop.tau_to_parameters(0.5));

  // any real numbers are valid, however far from a fit
  parameters.setConstant(20.0);
  EXPECT_NO_THROW(bicop.set_parameters(parameters));
  EXPECT_TRUE(bicop.pdf(probe_points()).allFinite());
  EXPECT_TRUE(bicop.hfunc1(probe_points()).allFinite());
}

// Integer weights are repeated observations, once the penalty is put on the
// same footing: weights sum to the number of rows.
TEST(bicop_atoms8, weights_are_repetitions)
{
  const Bicop truth(
    BicopFamily::clayton, 0, Eigen::MatrixXd::Constant(1, 1, 2.0));
  const Eigen::MatrixXd u = truth.simulate(300, false, { 5 });
  Eigen::MatrixXd repeated(450, 2);
  repeated << u, u.topRows(150);
  Eigen::VectorXd weights = Eigen::VectorXd::Ones(300);
  weights.head(150).setConstant(2.0);

  for (const bool discrete : { false, true }) {
    const std::vector<std::string> types = { discrete ? "d" : "c", "c" };
    auto prepare = [&](const Eigen::MatrixXd& data) {
      return discrete ? discretize(data, 4, 0) : data;
    };
    FitControlsBicop controls;
    controls.set_weights(weights);
    const Bicop weighted = fit_atoms8(prepare(u), types, controls);
    FitControlsBicop heavier;
    heavier.set_nonparametric_mult(1.5);
    const Bicop plain = fit_atoms8(prepare(repeated), types, heavier);
    EXPECT_TRUE(
      all_close(weighted.get_parameters(), plain.get_parameters(), 1e-2, 2e-3))
      << "discrete = " << discrete;
    EXPECT_NEAR(1.5 * weighted.get_loglik(), plain.get_loglik(), 1e-2)
      << "discrete = " << discrete;
  }
}

TEST(bicop_atoms8, multiplier_scales_the_penalty)
{
  const Bicop truth(
    BicopFamily::clayton, 0, Eigen::MatrixXd::Constant(1, 1, 2.0));
  const Eigen::MatrixXd u = truth.simulate(500, false, { 5 });
  double npars = std::numeric_limits<double>::infinity();
  double loglik = std::numeric_limits<double>::infinity();
  for (double mult : { 0.1, 1.0, 10.0, 1000.0 }) {
    FitControlsBicop controls;
    controls.set_nonparametric_mult(mult);
    const Bicop bicop = fit_atoms8(u, { "c", "c" }, controls);
    EXPECT_LT(bicop.get_npars(), npars) << mult;
    EXPECT_LT(bicop.get_loglik(), loglik) << mult;
    npars = bicop.get_npars();
    loglik = bicop.get_loglik();
  }
}

TEST(bicop_atoms8, handles_missing_values_ties_and_small_samples)
{
  const Eigen::MatrixXd u = tools_stats::simulate_uniform(40, 2, false, { 5 });
  Eigen::MatrixXd with_nan(42, 2);
  with_nan << u, 0.5, std::numeric_limits<double>::quiet_NaN(),
    std::numeric_limits<double>::quiet_NaN(), 0.1;
  EXPECT_EQ(fit_atoms8(with_nan).get_parameters(),
            fit_atoms8(u).get_parameters());

  std::vector<Eigen::MatrixXd> samples;
  for (Eigen::Index n : { 1, 2, 40 }) {
    samples.emplace_back(u.topRows(n));
    samples.emplace_back(Eigen::MatrixXd::Constant(n, 2, 0.3));
    samples.emplace_back(u.col(0).head(n).replicate(1, 2));
    samples.emplace_back(Eigen::MatrixXd::Constant(n, 2, 1e-10));
  }
  for (const auto& sample : samples) {
    for (const auto& types : std::vector<std::vector<std::string>>{
           { "c", "c" }, { "d", "c" }, { "d", "d" } }) {
      const bool discrete = types[0] == "d";
      const Bicop bicop = fit_atoms8(
        discrete ? discretize(sample, 3, types[1] == "d" ? 2 : 0) : sample,
        types);
      EXPECT_TRUE(bicop.get_parameters().allFinite());
      EXPECT_TRUE(std::isfinite(bicop.get_loglik()));
      EXPECT_TRUE(std::isfinite(bicop.get_npars()));
      EXPECT_TRUE(
        bicop.pdf(discrete ? discretize(sample, 3, 2) : sample).allFinite());
    }
  }
}

// Two binary variables have one free cell probability. The fit has to match
// the observed one, whatever it does within the cells.
TEST(bicop_atoms8, binary_pairs_are_saturated)
{
  for (double rho : { -0.5, 0.0, 0.7 }) {
    const Bicop truth(
      BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, rho));
    // margins as in the sample: cut at the medians
    const Eigen::MatrixXd u = discretize(
      tools_stats::to_pseudo_obs(truth.simulate(4000, false, { 5 })), 2, 2);
    Bicop bicop = fit_atoms8(u, { "d", "d" });
    bicop.set_var_types({ "c", "c" });
    double both = 0.0;
    for (Eigen::Index i = 0; i < u.rows(); ++i) {
      both += (u(i, 0) < 0.75) && (u(i, 1) < 0.75);
    }
    Eigen::MatrixXd corner(1, 2);
    corner << 0.5, 0.5;
    EXPECT_NEAR(
      bicop.cdf(corner)(0), both / static_cast<double>(u.rows()), 2e-3)
      << rho;
    EXPECT_LT(bicop.get_npars(), 1.5) << rho;
  }
}

// An interval stands for its probability: the fit is about as good as that of
// the true family, on fresh data and in the reported log-likelihood.
TEST(bicop_atoms8, discrete_fit_is_accurate)
{
  const std::vector<std::vector<int>> levels = {
    { 2, 0 }, { 0, 5 }, { 3, 7 }, { 50, 50 }
  };
  size_t next = 0;
  for (const auto& truth : truths()) {
    if (std::fabs(truth.bicop.get_tau()) > 0.8) {
      continue;
    }
    // each copula with one pair of levels
    const auto& k = levels[next++ % levels.size()];
    const std::vector<std::string> types = { k[0] > 0 ? "d" : "c",
                                             k[1] > 0 ? "d" : "c" };
    const Eigen::MatrixXd u =
      discretize(truth.bicop.simulate(1000, false, { 5 }), k[0], k[1]);
    const Eigen::MatrixXd fresh =
      discretize(truth.bicop.simulate(10000, false, { 6 }), k[0], k[1]);
    const Bicop bicop = fit_atoms8(u, types);
    Bicop expected = truth.bicop;
    expected.set_var_types(types);
    const double divergence =
      (expected.pdf(fresh).array().log() - bicop.pdf(fresh).array().log())
        .mean();
    EXPECT_LT(divergence, 0.01)
      << truth.label << ", levels " << k[0] << " and " << k[1];
    EXPECT_GT(bicop.get_loglik(), expected.loglik(u) - 5.0)
      << truth.label << ", levels " << k[0] << " and " << k[1];
    EXPECT_NEAR(bicop.get_loglik(), bicop.loglik(u), 1e-8);

    // the same pair with its arguments swapped
    if (next <= levels.size()) {
      Eigen::MatrixXd swapped(u.rows(), 4);
      swapped << u.col(1), u.col(0), u.col(3), u.col(2);
      Bicop refit = fit_atoms8(swapped, { types[1], types[0] });
      refit.flip();
      EXPECT_EQ(refit.get_parameters(), bicop.get_parameters())
        << truth.label << ", levels " << k[0] << " and " << k[1];
    }
  }
  EXPECT_GE(next, levels.size());
}

TEST(bicop_atoms8, is_selected_when_named)
{
  for (const auto& set :
       { bicop_families::all, bicop_families::nonparametric }) {
    EXPECT_FALSE(tools_stl::is_member(BicopFamily::atoms8, set));
  }
  EXPECT_EQ(get_family_enum("ATOMS8"), BicopFamily::atoms8);

  const FitControlsBicop controls({ BicopFamily::indep, BicopFamily::atoms8 });
  const auto u = tools_stats::simulate_uniform(500, 2, false, { 5 });
  EXPECT_EQ(Bicop(u, controls).get_family(), BicopFamily::indep);
  const Bicop truth(
    BicopFamily::gaussian, 0, Eigen::MatrixXd::Constant(1, 1, -0.4));
  const Bicop selected(truth.simulate(500, false, { 5 }), controls);
  EXPECT_EQ(selected.get_family(), BicopFamily::atoms8);
  EXPECT_NE(selected.str().find("52 coefficients"), std::string::npos);
  EXPECT_LT(selected.get_tau(), -0.1);
  EXPECT_LT(selected.get_beta(), -0.1);
}

TEST(bicop_atoms8, fits_vines)
{
  Eigen::MatrixXd z = tools_stats::simulate_normal(400, 4, false, { 5 });
  z.col(1) += z.col(0);
  z.col(2) += z.col(1);
  z.col(3) -= z.col(0);
  const Eigen::MatrixXd u = tools_stats::to_pseudo_obs(z);

  FitControlsVinecop controls({ BicopFamily::indep, BicopFamily::atoms8 });
  Vinecop vine(4);
  vine.select(u, controls);
  EXPECT_EQ(vine.get_family(0, 0), BicopFamily::atoms8);
  EXPECT_NEAR(vine.loglik(u), vine.get_loglik(), 1e-6);
  EXPECT_NE(vine.str().find("52 coefficients"), std::string::npos);

  controls.set_num_threads(3);
  Vinecop threaded(4);
  threaded.select(u, controls);
  EXPECT_EQ(threaded.pdf(u), vine.pdf(u));
  EXPECT_EQ(Vinecop(vine.to_json()).pdf(u), vine.pdf(u));

  const Eigen::MatrixXd w = tools_stats::simulate_uniform(100, 4, false, { 6 });
  EXPECT_TRUE(
    all_close(vine.rosenblatt(vine.inverse_rosenblatt(w)), w, 1e-6, 1e-6));
}

}

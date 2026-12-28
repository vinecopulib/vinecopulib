// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <algorithm>
#include <boost/math/special_functions/legendre.hpp>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vinecopulib/bicop/family.hpp>
#include <vinecopulib/misc/tools_interpolation.hpp>
#include <vinecopulib/misc/tools_stats.hpp>

namespace vinecopulib {

inline Atoms8Bicop::Atoms8Bicop()
{
  family_ = BicopFamily::atoms8;
  static const auto independence = make_grid(Eigen::VectorXd::Zero(n_pars));
  theta_ = Eigen::VectorXd::Zero(n_pars);
  interp_grid_ = independence;
}

inline BicopPtr
Atoms8Bicop::clone() const
{
  return std::make_shared<Atoms8Bicop>(*this);
}

inline Eigen::MatrixXd
Atoms8Bicop::get_parameters() const
{
  return theta_;
}

inline Eigen::MatrixXd
Atoms8Bicop::get_parameters_lower_bounds() const
{
  return Eigen::MatrixXd::Constant(
    n_pars, 1, -std::numeric_limits<double>::infinity());
}

inline Eigen::MatrixXd
Atoms8Bicop::get_parameters_upper_bounds() const
{
  return Eigen::MatrixXd::Constant(
    n_pars, 1, std::numeric_limits<double>::infinity());
}

inline void
Atoms8Bicop::set_parameters(const Eigen::MatrixXd& parameters)
{
  if ((parameters.rows() != n_pars) || (parameters.cols() != 1)) {
    std::stringstream message;
    message << "parameters must be a " << n_pars << " x 1 matrix, got "
            << parameters.rows() << " rows and " << parameters.cols()
            << " columns.";
    throw std::runtime_error(message.str());
  }
  if (!parameters.allFinite()) {
    throw std::runtime_error("parameters must be finite.");
  }
  theta_ = parameters.col(0);
  interp_grid_ = make_grid(theta_);
}

inline void
Atoms8Bicop::flip()
{
  theta_ = flip_parameters(theta_);
  KernelBicop::flip();
}

//! @name Matrix operations
//!
//! All products and solves go through these, which keeps the number of
//! templates to instantiate small.
//! @{

//! `a * b`
inline Eigen::MatrixXd
Atoms8Bicop::times(const MatrixRef& a, const MatrixRef& b)
{
  return a * b;
}

//! `a' * b`
inline Eigen::MatrixXd
Atoms8Bicop::cross(const MatrixRef& a, const MatrixRef& b)
{
  return a.transpose() * b;
}

//! `a^{-1} * b` for a positive definite `a`
inline Eigen::MatrixXd
Atoms8Bicop::solve(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b)
{
  return a.llt().solve(b);
}

//! `t' * (a + diag(d)) * t`
inline Eigen::MatrixXd
Atoms8Bicop::project(const Eigen::MatrixXd& t,
                     Eigen::MatrixXd a,
                     const Eigen::VectorXd& d)
{
  a.diagonal() += d;
  return cross(t, times(a, t));
}
//! @}

//! @name The shapes
//! @{

//! position of `H_j H_k` among the products with `j <= k`
inline Eigen::Index
Atoms8Bicop::product_index(Eigen::Index j, Eigen::Index k)
{
  const Eigen::Index low = std::min(j, k);
  return low * n_hermite - low * (low + 1) / 2 + std::max(j, k);
}

//! the degrees `(j, k)` of the polynomial shapes, in the order of the
//! parameters
inline const std::vector<std::pair<Eigen::Index, Eigen::Index>>&
Atoms8Bicop::degrees()
{
  static const std::vector<std::pair<Eigen::Index, Eigen::Index>> pairs = [] {
    std::vector<std::pair<Eigen::Index, Eigen::Index>> p;
    for (Eigen::Index j = 0; j < n_hermite; ++j) {
      for (Eigen::Index k = (j == 0) ? 1 : 0; j + k < n_hermite; ++k) {
        p.emplace_back(j, k);
      }
    }
    return p;
  }();
  return pairs;
}

//! means of the shapes under independence
inline const Eigen::VectorXd&
Atoms8Bicop::independence_means()
{
  static const Eigen::VectorXd means =
    get_moments(get_quadrature(0), get_quadrature(0).weights).mean;
  return means;
}

//! @param u Points on the copula scale.
//! @param z The same points on the normal scale.
inline Atoms8Bicop::Margin
Atoms8Bicop::make_margin(const Eigen::VectorXd& u, const Eigen::VectorXd& z)
{
  static const double lower =
    tools_stats::pnorm(Eigen::MatrixXd::Constant(1, 1, -3.5))(0);
  const Eigen::Index n = u.size();
  Margin margin;
  Eigen::MatrixXd& h = margin.hermite;
  h.resize(n, n_hermite);
  h.col(0).setOnes();
  h.col(1) = z.cwiseMax(-3.5).cwiseMin(3.5);
  for (Eigen::Index k = 1; k + 1 < n_hermite; ++k) {
    const auto degree = static_cast<double>(k);
    const double a = 1.0 / std::sqrt(degree + 1.0);
    const double b = std::sqrt(degree) * a;
    for (Eigen::Index i = 0; i < n; ++i) {
      h(i, k + 1) = a * h(i, 1) * h(i, k) - b * h(i, k - 1);
    }
  }

  Eigen::MatrixXd clipped(n, 2);
  for (Eigen::Index i = 0; i < n; ++i) {
    clipped(i, 0) = std::min(std::max(u(i), lower), 1.0 - lower);
    clipped(i, 1) = std::min(std::max(1.0 - u(i), lower), 1.0 - lower);
  }
  Eigen::MatrixXd logs = clipped.array().log();
  Eigen::MatrixXd& t = margin.tails;
  t.resize(n, 6);
  t.middleCols(2, 2) = logs;
  logs = (-logs).array().log();
  t.rightCols(2) = logs;
  for (Eigen::Index j = 0; j < 2; ++j) {
    for (Eigen::Index i = 0; i < n; ++i) {
      t(i, j) = 1.0 / (clipped(i, j) * clipped(i, j));
    }
  }
  return margin;
}

//! the log-densities of the Clayton and the Gumbel copula with parameter 2, at
//! the four reflections
inline Eigen::MatrixXd
Atoms8Bicop::raw_atoms(const Eigen::MatrixXd& tails1,
                       const Eigen::MatrixXd& tails2)
{
  static const Eigen::Index sides[4][2] = {
    { 0, 0 }, { 1, 1 }, { 0, 1 }, { 1, 0 }
  };
  const Eigen::Index n = tails1.rows();
  // for each reflection, `u^{-2} + v^{-2} - 1` and `log(u)^2 + log(v)^2`
  Eigen::MatrixXd inner(n, n_atoms);
  for (Eigen::Index r = 0; r < 4; ++r) {
    const Eigen::Index a = sides[r][0], b = sides[r][1];
    for (Eigen::Index i = 0; i < n; ++i) {
      const double x = tails1(i, 2 + a), y = tails2(i, 2 + b);
      inner(i, r) = tails1(i, a) + tails2(i, b) - 1.0;
      inner(i, 4 + r) = x * x + y * y;
    }
  }
  const Eigen::MatrixXd logs = inner.array().log();
  const Eigen::MatrixXd roots = inner.rightCols(4).array().sqrt();
  Eigen::MatrixXd root_logs = roots.array() + 1.0;
  root_logs = root_logs.array().log();

  Eigen::MatrixXd atoms(n, n_atoms);
  const double log3 = std::log(3.0);
  for (Eigen::Index r = 0; r < 4; ++r) {
    const Eigen::Index a = sides[r][0], b = sides[r][1];
    for (Eigen::Index i = 0; i < n; ++i) {
      const double sum = tails1(i, 2 + a) + tails2(i, 2 + b);
      atoms(i, r) = log3 - 3.0 * sum - 2.5 * logs(i, r);
      atoms(i, 4 + r) = root_logs(i, r) - roots(i, r) - sum -
                        1.5 * logs(i, 4 + r) + tails1(i, 4 + a) +
                        tails2(i, 4 + b);
    }
  }
  return atoms;
}

//! mean and standard deviation of the raw atoms under independence
inline const Eigen::MatrixXd&
Atoms8Bicop::atom_moments()
{
  static const Eigen::MatrixXd moments = [] {
    Eigen::VectorXd u, w;
    interval_nodes(0.0, 1.0, 64, u, w);
    const Margin margin = make_margin(u, tools_stats::qnorm(u));
    const Eigen::MatrixXd atoms = over_pairs(margin.tails, raw_atoms);
    const Eigen::Index m = u.size();
    Eigen::MatrixXd sums(2, n_atoms);
    for (Eigen::Index a = 0; a < n_atoms; ++a) {
      double first = 0.0, second = 0.0;
      for (Eigen::Index i = 0; i < atoms.rows(); ++i) {
        const double weight = w(i % m) * w(i / m);
        first += weight * atoms(i, a);
        second += weight * atoms(i, a) * atoms(i, a);
      }
      sums(0, a) = first;
      sums(1, a) = std::sqrt(second - first * first);
    }
    return sums;
  }();
  return moments;
}

inline Eigen::MatrixXd
Atoms8Bicop::standardized_atoms(const Eigen::MatrixXd& tails1,
                                const Eigen::MatrixXd& tails2)
{
  const Eigen::MatrixXd& moments = atom_moments();
  Eigen::MatrixXd atoms = raw_atoms(tails1, tails2);
  for (Eigen::Index a = 0; a < n_atoms; ++a) {
    const double mean = moments(0, a), scale = 1.0 / moments(1, a);
    for (Eigen::Index i = 0; i < atoms.rows(); ++i) {
      atoms(i, a) = (atoms(i, a) - mean) * scale;
    }
  }
  return atoms;
}

//! @brief Atoms at every pair of nodes, the first varying fastest.
//!
//! @param tails The inputs of the atoms at the nodes.
//! @param atoms Either `raw_atoms()` or `standardized_atoms()`.
inline Eigen::MatrixXd
Atoms8Bicop::over_pairs(const Eigen::MatrixXd& tails,
                        Eigen::MatrixXd (*atoms)(const Eigen::MatrixXd&,
                                                 const Eigen::MatrixXd&))
{
  const Eigen::Index m = tails.rows();
  Eigen::MatrixXd out(m * m, n_atoms), second(m, tails.cols());
  for (Eigen::Index b = 0; b < m; ++b) {
    for (Eigen::Index j = 0; j < tails.cols(); ++j) {
      second.col(j).setConstant(tails(b, j));
    }
    out.middleRows(b * m, m) = atoms(tails, second);
  }
  return out;
}

//! the sums `theta_jk` as the matrix of a bilinear form in the polynomials
inline Eigen::MatrixXd
Atoms8Bicop::hermite_coefficients(const Eigen::VectorXd& theta)
{
  Eigen::MatrixXd coef = Eigen::MatrixXd::Zero(n_hermite, n_hermite);
  for (Eigen::Index p = 0; p < n_poly; ++p) {
    const auto [j, k] = degrees()[static_cast<size_t>(p)];
    coef(j, k) = theta(p);
  }
  return coef;
}

//! the parameters of the copula with its arguments swapped
inline Eigen::VectorXd
Atoms8Bicop::flip_parameters(const Eigen::VectorXd& theta)
{
  Eigen::VectorXd flipped = theta;
  const Eigen::MatrixXd coef = hermite_coefficients(theta);
  for (Eigen::Index p = 0; p < n_poly; ++p) {
    const auto [j, k] = degrees()[static_cast<size_t>(p)];
    flipped(p) = coef(k, j);
  }
  // the reflections in one argument trade places
  std::swap(flipped(n_poly + 2), flipped(n_poly + 3));
  std::swap(flipped(n_poly + 6), flipped(n_poly + 7));
  return flipped;
}
//! @}

//! @name Quadrature
//! @{

//! Gauss-Legendre nodes and weights on `[-1, 1]`, ascending.
inline void
Atoms8Bicop::legendre_nodes(Eigen::Index size,
                            Eigen::VectorXd& nodes,
                            Eigen::VectorXd& weights)
{
  const int n = static_cast<int>(size);
  // the nonnegative zeros, ascending
  const std::vector<double> zeros = boost::math::legendre_p_zeros<double>(n);
  nodes.resize(size);
  weights.resize(size);
  const auto half = static_cast<Eigen::Index>(zeros.size());
  for (Eigen::Index i = 0; i < half; ++i) {
    const double x = zeros[static_cast<size_t>(i)];
    const double slope = boost::math::legendre_p_prime(n, x);
    nodes(size - half + i) = x;
    nodes(half - 1 - i) = -x;
    weights(size - half + i) = 2.0 / ((1.0 - x * x) * slope * slope);
    weights(half - 1 - i) = weights(size - half + i);
  }
}

//! @brief Nodes and weights for the uniform measure on an interval.
//!
//! @details The shapes are constant where the normal score is beyond 3.5 in
//! magnitude and smooth in it elsewhere. One node carries the mass of each
//! constant part and Gauss-Legendre nodes on the normal scale the rest, so the
//! rule converges geometrically for functions of the shapes.
//!
//! @param lower,upper The interval, within `[0, 1]`.
//! @param size Number of Gauss-Legendre nodes.
//! @param nodes Filled with the nodes, on the copula scale.
//! @param weights Filled with the weights, which sum to one.
inline void
Atoms8Bicop::interval_nodes(double lower,
                            double upper,
                            Eigen::Index size,
                            Eigen::VectorXd& nodes,
                            Eigen::VectorXd& weights)
{
  if (!(upper > lower)) {
    nodes = Eigen::VectorXd::Constant(1, upper);
    weights = Eigen::VectorXd::Ones(1);
    return;
  }
  Eigen::MatrixXd clip(2, 1);
  clip << -3.5, 3.5;
  clip = tools_stats::pnorm(clip);
  Eigen::MatrixXd ends(2, 1);
  ends << std::min(std::max(lower, clip(0)), clip(1)),
    std::max(std::min(upper, clip(1)), clip(0));
  ends = tools_stats::qnorm(ends);

  Eigen::VectorXd x, w;
  legendre_nodes(size, x, w);
  const double half = (ends(1) - ends(0)) / 2.0;
  const double center = (ends(0) + ends(1)) / 2.0;
  for (Eigen::Index i = 0; i < size; ++i) {
    x(i) = center + half * x(i);
  }
  const Eigen::MatrixXd u = tools_stats::pnorm(x);
  const Eigen::MatrixXd density = tools_stats::dnorm(x);

  nodes.resize(size + 2);
  weights.resize(size + 2);
  nodes(0) = clip(0);
  weights(0) = std::max(std::min(upper, clip(0)) - lower, 0.0);
  nodes(size + 1) = clip(1);
  weights(size + 1) = std::max(upper - std::max(lower, clip(1)), 0.0);
  for (Eigen::Index i = 0; i < size; ++i) {
    nodes(i + 1) = u(i);
    weights(i + 1) = half * w(i) * density(i);
  }
  weights /= weights.sum();
}

inline Atoms8Bicop::Quadrature
Atoms8Bicop::make_quadrature(Eigen::Index size)
{
  Eigen::VectorXd u, w;
  interval_nodes(0.0, 1.0, size, u, w);
  const Margin margin = make_margin(u, tools_stats::qnorm(u));
  const Eigen::Index m = u.size();
  Quadrature rule;
  rule.hermite = margin.hermite;
  rule.products.resize(m, n_products);
  for (Eigen::Index j = 0; j < n_hermite; ++j) {
    for (Eigen::Index k = j; k < n_hermite; ++k) {
      const Eigen::Index col = product_index(j, k);
      for (Eigen::Index i = 0; i < m; ++i) {
        rule.products(i, col) = rule.hermite(i, j) * rule.hermite(i, k);
      }
    }
  }
  rule.atoms = over_pairs(margin.tails, standardized_atoms);
  rule.weights = w * w.transpose();
  return rule;
}

//! the rules a fit moves through as the dependence gets stronger
inline const Atoms8Bicop::Quadrature&
Atoms8Bicop::get_quadrature(int level)
{
  if (level == 0) {
    static const Quadrature coarse = make_quadrature(32);
    return coarse;
  }
  if (level == 1) {
    static const Quadrature medium = make_quadrature(64);
    return medium;
  }
  static const Quadrature fine = make_quadrature(128);
  return fine;
}
//! @}

//! @name Model moments
//! @{

//! the exponent `theta' * s` at the pairs of nodes with the given shapes
inline Eigen::MatrixXd
Atoms8Bicop::exponent(const Eigen::MatrixXd& hermite,
                      const Eigen::MatrixXd& atoms,
                      const Eigen::VectorXd& theta)
{
  const Eigen::Index m = hermite.rows();
  const Eigen::MatrixXd half = times(hermite, hermite_coefficients(theta));
  Eigen::MatrixXd out = times(half, hermite.transpose());
  const Eigen::MatrixXd rest = times(atoms, theta.tail(n_atoms));
  for (Eigen::Index i = 0; i < m * m; ++i) {
    out.data()[i] += rest.data()[i];
  }
  return out;
}

//! @brief The logarithm of the normalizing constant.
//!
//! @param rule The quadrature.
//! @param theta The parameters.
//! @param prob Filled with the probabilities of the pairs of nodes under the
//!   normalized density.
inline double
Atoms8Bicop::log_partition(const Quadrature& rule,
                           const Eigen::VectorXd& theta,
                           Eigen::MatrixXd& prob)
{
  prob = exponent(rule.hermite, rule.atoms, theta);
  const double largest = prob.maxCoeff();
  prob = (prob.array() - largest).exp();
  prob = prob.cwiseProduct(rule.weights);
  const double sum = prob.sum();
  prob /= sum;
  return std::log(sum) + largest;
}

//! @brief Mean and covariance of the shapes.
//!
//! @details The second moments of the polynomial shapes are those of products
//! of a function of one coordinate and a function of the other, so they are
//! summed over one coordinate at a time.
//!
//! @param rule The quadrature.
//! @param prob The probabilities of the pairs of nodes.
inline Atoms8Bicop::Moments
Atoms8Bicop::get_moments(const Quadrature& rule, const Eigen::MatrixXd& prob)
{
  const Eigen::Index m = prob.rows();
  const Eigen::MatrixXd second =
    cross(rule.products, times(prob, rule.products));

  Moments moments;
  moments.mean.resize(n_pars);
  moments.cov.setZero(n_pars, n_pars);
  for (Eigen::Index p = 0; p < n_poly; ++p) {
    const auto [j, k] = degrees()[static_cast<size_t>(p)];
    moments.mean(p) = second(product_index(0, j), product_index(0, k));
    for (Eigen::Index q = 0; q <= p; ++q) {
      const auto [l, r] = degrees()[static_cast<size_t>(q)];
      moments.cov(p, q) = second(product_index(j, l), product_index(k, r));
    }
  }

  Eigen::MatrixXd weighted = rule.atoms;
  for (Eigen::Index a = 0; a < n_atoms; ++a) {
    for (Eigen::Index i = 0; i < m * m; ++i) {
      weighted(i, a) *= prob.data()[i];
    }
    moments.mean(n_poly + a) = weighted.col(a).sum();
  }
  const Eigen::MatrixXd squares = cross(rule.atoms, weighted);
  for (Eigen::Index a = 0; a < n_atoms; ++a) {
    const Eigen::Map<const Eigen::MatrixXd> atom(weighted.col(a).data(), m, m);
    const Eigen::MatrixXd mixed =
      cross(rule.hermite, times(atom, rule.hermite));
    for (Eigen::Index p = 0; p < n_poly; ++p) {
      const auto [j, k] = degrees()[static_cast<size_t>(p)];
      moments.cov(n_poly + a, p) = mixed(j, k);
    }
    for (Eigen::Index b = 0; b <= a; ++b) {
      moments.cov(n_poly + a, n_poly + b) = squares(a, b);
    }
  }
  moments.center();
  return moments;
}

//! subtracts the outer product of the mean from the lower triangle of the
//! second moments and fills the upper one
inline void
Atoms8Bicop::Moments::center()
{
  for (Eigen::Index q = 0; q < n_pars; ++q) {
    for (Eigen::Index p = q; p < n_pars; ++p) {
      cov(p, q) -= mean(p) * mean(q);
      cov(q, p) = cov(p, q);
    }
  }
}
//! @}

//! @name The stored density
//! @{

inline Atoms8Bicop::Lattice
Atoms8Bicop::make_lattice()
{
  const Eigen::Index m = 64;
  const Eigen::VectorXd inner = Eigen::VectorXd::LinSpaced(m - 2, -3.5, 3.5);
  Lattice lattice;
  lattice.knots.resize(m);
  lattice.knots << 0.0, tools_stats::pnorm(inner), 1.0;

  // the knots, and the midpoints between them
  Eigen::VectorXd u(2 * m - 1);
  for (Eigen::Index i = 0; i < m; ++i) {
    u(2 * i) = lattice.knots(i);
    if (i > 0) {
      u(2 * i - 1) = (lattice.knots(i - 1) + lattice.knots(i)) / 2.0;
    }
  }
  const Margin margin = make_margin(u, tools_stats::qnorm(u));
  lattice.hermite = margin.hermite;
  lattice.atoms = over_pairs(margin.tails, standardized_atoms);

  // Simpson's rule for the hat function of each knot
  lattice.average.setZero(m, 3);
  for (Eigen::Index i = 0; i < m; ++i) {
    const double left = (i > 0) ? lattice.knots(i) - lattice.knots(i - 1) : 0.0;
    const double right =
      (i + 1 < m) ? lattice.knots(i + 1) - lattice.knots(i) : 0.0;
    const double scale = 1.0 / (3.0 * (left + right));
    lattice.average(i, 0) = 2.0 * left * scale;
    lattice.average(i, 1) = (left + right) * scale;
    lattice.average(i, 2) = 2.0 * right * scale;
  }
  return lattice;
}

inline const Atoms8Bicop::Lattice&
Atoms8Bicop::get_lattice()
{
  static const Lattice lattice = make_lattice();
  return lattice;
}

//! @brief The copula density with the given parameters, on a grid.
//!
//! @details On average, the bilinear interpolant of a function exceeds it by
//! as much as the average of the function over the neighborhood of a knot
//! exceeds its value there. Every value is therefore divided by the ratio of
//! the two, which cancels the leading term of the interpolation error.
//!
//! Every step commutes with a swap of the arguments, bit for bit.
inline std::shared_ptr<const tools_interpolation::InterpolationGrid>
Atoms8Bicop::make_grid(const Eigen::VectorXd& theta)
{
  const Lattice& lattice = get_lattice();
  const Eigen::Index m = lattice.knots.size();
  Eigen::MatrixXd density =
    exponent(lattice.hermite, lattice.atoms, theta) +
    exponent(lattice.hermite, lattice.atoms, flip_parameters(theta))
      .transpose();
  const double largest = density.maxCoeff();
  density = 0.5 * density;
  density = (density.array() - 0.5 * largest).exp();

  // averages over the neighborhoods of the knots, one coordinate at a time;
  // the result is transposed
  auto average = [&](const Eigen::MatrixXd& fine) {
    Eigen::MatrixXd out(m, fine.rows());
    for (Eigen::Index i = 0; i < m; ++i) {
      const Eigen::Index last = fine.cols() - 1;
      const Eigen::Index left = std::max(2 * i - 1, Eigen::Index(0));
      const Eigen::Index right = std::min(2 * i + 1, last);
      for (Eigen::Index j = 0; j < fine.rows(); ++j) {
        out(i, j) = lattice.average(i, 0) * fine(j, left) +
                    lattice.average(i, 1) * fine(j, 2 * i) +
                    lattice.average(i, 2) * fine(j, right);
      }
    }
    return out;
  };
  const Eigen::MatrixXd averages = average(average(density));
  const Eigen::MatrixXd flipped = average(average(density.transpose()));

  Eigen::MatrixXd values(m, m);
  for (Eigen::Index b = 0; b < m; ++b) {
    for (Eigen::Index a = 0; a < m; ++a) {
      const double value = density(2 * a, 2 * b);
      const double mean = 0.5 * (averages(a, b) + flipped(b, a));
      // the average vanishes only where the density underflows
      values(a, b) = (mean > 0.0) ? value * (value / mean) : 0.0;
    }
  }
  // on the scale of a density, which the normalization of the margins assumes
  values /= values.mean();
  return std::make_shared<const tools_interpolation::InterpolationGrid>(
    lattice.knots, values);
}
//! @}

//! @name Estimation
//! @{

//! weighted means of the shapes over the observations
inline Eigen::VectorXd
Atoms8Bicop::mean_shapes(const Eigen::MatrixXd& data,
                         const Eigen::VectorXd& weights)
{
  const Eigen::Index n = data.rows();
  const bool weighted = weights.size() > 0;
  Eigen::MatrixXd products = Eigen::MatrixXd::Zero(n_hermite, n_hermite);
  Eigen::VectorXd mean = Eigen::VectorXd::Zero(n_pars);
  const Eigen::Index chunk = 2048;
  for (Eigen::Index start = 0; start < n; start += chunk) {
    const Eigen::Index size = std::min(chunk, n - start);
    const Eigen::MatrixXd u = data.block(start, 0, size, 2);
    const Eigen::MatrixXd z = tools_stats::qnorm(u);
    Margin first = make_margin(u.col(0), z.col(0));
    const Margin second = make_margin(u.col(1), z.col(1));
    Eigen::MatrixXd atoms = standardized_atoms(first.tails, second.tails);
    if (weighted) {
      for (Eigen::Index j = 0; j < n_hermite; ++j) {
        for (Eigen::Index i = 0; i < size; ++i) {
          first.hermite(i, j) *= weights(start + i);
        }
      }
      for (Eigen::Index a = 0; a < n_atoms; ++a) {
        for (Eigen::Index i = 0; i < size; ++i) {
          atoms(i, a) *= weights(start + i);
        }
      }
    }
    products += cross(first.hermite, second.hermite);
    for (Eigen::Index a = 0; a < n_atoms; ++a) {
      mean(n_poly + a) += atoms.col(a).sum();
    }
  }
  for (Eigen::Index p = 0; p < n_poly; ++p) {
    const auto [j, k] = degrees()[static_cast<size_t>(p)];
    mean(p) = products(j, k);
  }
  mean /= weighted ? weights.sum() : static_cast<double>(n);
  return mean;
}

//! the distinct rectangles of the observations and quadrature nodes for them;
//! a continuous variable contributes intervals of length zero
inline Atoms8Bicop::Rectangles
Atoms8Bicop::find_rectangles(const Eigen::MatrixXd& data,
                             const Eigen::VectorXd& weights) const
{
  const Eigen::Index n = data.rows();
  Rectangles out;
  std::vector<Eigen::Index> ids[2];
  for (Eigen::Index v = 0; v < 2; ++v) {
    // number the distinct intervals
    std::map<std::pair<double, double>, Eigen::Index> distinct;
    ids[v].resize(static_cast<size_t>(n));
    std::vector<std::pair<double, double>> intervals;
    for (Eigen::Index i = 0; i < n; ++i) {
      const double upper = data(i, v);
      const double lower =
        (var_types_[static_cast<size_t>(v)] == "d") ? data(i, 2 + v) : upper;
      const std::pair<double, double> interval = std::minmax(lower, upper);
      const auto [entry, is_new] =
        distinct.emplace(interval, static_cast<Eigen::Index>(intervals.size()));
      if (is_new) {
        intervals.push_back(interval);
      }
      ids[v][static_cast<size_t>(i)] = entry->second;
    }

    // as many nodes as the width of the interval on the normal scale asks for
    Eigen::MatrixXd ends(static_cast<Eigen::Index>(intervals.size()), 2);
    for (Eigen::Index i = 0; i < ends.rows(); ++i) {
      ends(i, 0) = intervals[static_cast<size_t>(i)].first;
      ends(i, 1) = intervals[static_cast<size_t>(i)].second;
    }
    const Eigen::MatrixXd z_ends = tools_stats::qnorm(ends);
    std::vector<double> nodes, node_weights;
    Rectangles::Side& side = out.sides[static_cast<size_t>(v)];
    Eigen::VectorXd u, w;
    for (Eigen::Index i = 0; i < ends.rows(); ++i) {
      const double width = std::min(std::max(z_ends(i, 1), -3.5), 3.5) -
                           std::min(std::max(z_ends(i, 0), -3.5), 3.5);
      const auto size = static_cast<Eigen::Index>(2.0 + std::ceil(4.0 * width));
      interval_nodes(ends(i, 0), ends(i, 1), size, u, w);
      side.starts.push_back(static_cast<Eigen::Index>(nodes.size()));
      nodes.insert(nodes.end(), u.data(), u.data() + u.size());
      node_weights.insert(node_weights.end(), w.data(), w.data() + w.size());
    }
    side.starts.push_back(static_cast<Eigen::Index>(nodes.size()));
    const Eigen::VectorXd all = Eigen::Map<const Eigen::VectorXd>(
      nodes.data(), static_cast<Eigen::Index>(nodes.size()));
    side.nodes = make_margin(all, tools_stats::qnorm(all));
    side.weights =
      Eigen::Map<const Eigen::VectorXd>(node_weights.data(), all.size());
  }

  std::map<std::pair<Eigen::Index, Eigen::Index>, double> counts;
  for (Eigen::Index i = 0; i < n; ++i) {
    const auto row = static_cast<size_t>(i);
    counts[{ ids[0][row], ids[1][row] }] +=
      (weights.size() > 0) ? weights(i) : 1.0;
  }
  out.total = 0.0;
  for (const auto& [intervals, count] : counts) {
    out.intervals.push_back(intervals);
    out.counts.push_back(count);
    out.total += count;
  }
  return out;
}

//! @brief Means of the shapes given the rectangles of the observations.
//!
//! @param rectangles The rectangles.
//! @param theta The parameters.
//! @param moments Filled with the mean and the covariance, over the
//!   observations, of the conditional mean given the rectangle.
//! @return The average log-probability of the rectangles, up to the
//!   normalizing constant of the density and the area of the rectangles.
inline double
Atoms8Bicop::conditional_moments(const Rectangles& rectangles,
                                 const Eigen::VectorXd& theta,
                                 Moments& moments)
{
  moments.mean.setZero(n_pars);
  moments.cov.setZero(n_pars, n_pars);
  const auto& sides = rectangles.sides;
  const Eigen::MatrixXd& hermite1 = sides[0].nodes.hermite;
  const Eigen::MatrixXd& hermite2 = sides[1].nodes.hermite;
  const Eigen::MatrixXd poly = times(hermite1, hermite_coefficients(theta));
  const size_t n_rect = rectangles.intervals.size();
  double value = 0.0;

  // the nodes of a rectangle are the pairs of nodes of its two intervals, the
  // first varying fastest
  struct Block
  {
    Eigen::Index row1, size1; // the nodes in the first argument
    Eigen::Index row2, size2; // and in the second
    Eigen::Index start;       // where their pairs start
  };
  std::vector<Block> blocks;
  Eigen::MatrixXd tails1, tails2, prob, means;
  size_t next = 0;
  while (next < n_rect) {
    // a few rectangles at a time
    const size_t begin = next;
    blocks.clear();
    Eigen::Index size = 0;
    while ((next < n_rect) && (size < 1024)) {
      const auto i = static_cast<size_t>(rectangles.intervals[next].first);
      const auto j = static_cast<size_t>(rectangles.intervals[next].second);
      const Eigen::Index row1 = sides[0].starts[i];
      const Eigen::Index row2 = sides[1].starts[j];
      blocks.push_back({ row1,
                         sides[0].starts[i + 1] - row1,
                         row2,
                         sides[1].starts[j + 1] - row2,
                         size });
      size += blocks.back().size1 * blocks.back().size2;
      ++next;
    }

    tails1.resize(size, sides[0].nodes.tails.cols());
    tails2.resize(size, sides[1].nodes.tails.cols());
    for (Eigen::Index c = 0; c < tails1.cols(); ++c) {
      Eigen::Index i = 0;
      for (const Block& b : blocks) {
        for (Eigen::Index k = 0; k < b.size2; ++k) {
          for (Eigen::Index l = 0; l < b.size1; ++l, ++i) {
            tails1(i, c) = sides[0].nodes.tails(b.row1 + l, c);
            tails2(i, c) = sides[1].nodes.tails(b.row2 + k, c);
          }
        }
      }
    }
    const Eigen::MatrixXd atoms = standardized_atoms(tails1, tails2);

    // densities, relative to the largest one of the rectangle, times the
    // weights of the nodes
    const auto n_blocks = static_cast<Eigen::Index>(blocks.size());
    Eigen::VectorXd largest(n_blocks);
    prob = times(atoms, theta.tail(n_atoms));
    for (Eigen::Index r = 0; r < n_blocks; ++r) {
      const Block& b = blocks[static_cast<size_t>(r)];
      double* part = prob.data() + b.start;
      for (Eigen::Index k = 0; k < b.size2; ++k) {
        for (Eigen::Index h = 0; h < n_hermite; ++h) {
          const double factor = hermite2(b.row2 + k, h);
          for (Eigen::Index l = 0; l < b.size1; ++l) {
            part[k * b.size1 + l] += poly(b.row1 + l, h) * factor;
          }
        }
      }
      const Eigen::Index n_pairs = b.size1 * b.size2;
      largest(r) = *std::max_element(part, part + n_pairs);
      for (Eigen::Index l = 0; l < n_pairs; ++l) {
        part[l] -= largest(r);
      }
    }
    prob = prob.array().exp();

    // conditional means, weighted by the root of the share of the observations
    means.resize(n_blocks, n_pars);
    for (Eigen::Index r = 0; r < n_blocks; ++r) {
      const Block& b = blocks[static_cast<size_t>(r)];
      double* part = prob.data() + b.start;
      const Eigen::Index n_pairs = b.size1 * b.size2;

      double sum = 0.0;
      double products[n_hermite][n_hermite] = {};
      for (Eigen::Index k = 0; k < b.size2; ++k) {
        const double weight2 = sides[1].weights(b.row2 + k);
        double line[n_hermite];
        for (Eigen::Index l = 0; l < b.size1; ++l) {
          part[k * b.size1 + l] *= sides[0].weights(b.row1 + l) * weight2;
        }
        for (Eigen::Index h = 0; h < n_hermite; ++h) {
          line[h] = 0.0;
          for (Eigen::Index l = 0; l < b.size1; ++l) {
            line[h] += part[k * b.size1 + l] * hermite1(b.row1 + l, h);
          }
        }
        sum += line[0]; // the first polynomial is constant
        for (Eigen::Index h = 0; h < n_hermite; ++h) {
          for (Eigen::Index j = 0; j < n_hermite; ++j) {
            products[j][h] += line[j] * hermite2(b.row2 + k, h);
          }
        }
      }

      const double share =
        rectangles.counts[begin + static_cast<size_t>(r)] / rectangles.total;
      value += share * (std::log(sum) + largest(r));
      const double root = std::sqrt(share);
      for (Eigen::Index p = 0; p < n_poly; ++p) {
        const auto [j, k] = degrees()[static_cast<size_t>(p)];
        means(r, p) = products[j][k] * root / sum;
      }
      for (Eigen::Index a = 0; a < n_atoms; ++a) {
        const double* atom = atoms.col(a).data() + b.start;
        double mean = 0.0;
        for (Eigen::Index l = 0; l < n_pairs; ++l) {
          mean += part[l] * atom[l];
        }
        means(r, n_poly + a) = mean * root / sum;
      }
      for (Eigen::Index p = 0; p < n_pars; ++p) {
        moments.mean(p) += root * means(r, p);
      }
    }
    moments.cov += cross(means, means);
  }
  moments.center();
  return value;
}

//! the rows of the identity that belong to the shapes of one argument alone,
//! for the arguments given, or to all other shapes
inline Eigen::MatrixXd
Atoms8Bicop::pick_shapes(bool first, bool second, bool others)
{
  std::vector<Eigen::Index> rows;
  for (Eigen::Index p = 0; p < n_pars; ++p) {
    bool marginal = false;
    if (p < n_poly) {
      const auto [j, k] = degrees()[static_cast<size_t>(p)];
      marginal = (first && (k == 0)) || (second && (j == 0));
    }
    if (marginal != others) {
      rows.push_back(p);
    }
  }
  Eigen::MatrixXd picked =
    Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(rows.size()), n_pars);
  for (size_t i = 0; i < rows.size(); ++i) {
    picked(static_cast<Eigen::Index>(i), rows[i]) = 1.0;
  }
  return picked;
}

//! the changes of all parameters that change those in `free` one at a time and
//! leave the means of the shapes in `fixed` in place, to first order
inline Eigen::MatrixXd
Atoms8Bicop::tangent_space(const Eigen::MatrixXd& fixed,
                           const Eigen::MatrixXd& free,
                           const Eigen::MatrixXd& cov)
{
  Eigen::MatrixXd tangent = free.transpose();
  if (fixed.rows() > 0) {
    const Eigen::MatrixXd fixed_t = fixed.transpose();
    const Eigen::MatrixXd rows = times(fixed, cov);
    tangent -=
      times(fixed_t, solve(times(rows, fixed_t), times(rows, tangent)));
  }
  return tangent;
}

//! @brief Gives selected shapes the means they have under independence.
//!
//! @details The parameters of these shapes have a unique value that does, the
//! minimizer of a convex function.
//!
//! @param rule The quadrature.
//! @param select A matrix picking the shapes, one per row.
//! @param theta The parameters; those of the shapes picked are replaced.
//! @param prob Filled as by `log_partition()`.
//! @return The log-partition function, or infinity if the parameters are too
//!   extreme for their values to be found.
inline double
Atoms8Bicop::center_shapes(const Quadrature& rule,
                           const Eigen::MatrixXd& select,
                           Eigen::VectorXd& theta,
                           Eigen::MatrixXd& prob)
{
  const double failed = std::numeric_limits<double>::infinity();
  const Eigen::MatrixXd select_t = select.transpose();
  // the objective is `A(theta) - target' * theta`
  const Eigen::VectorXd target =
    times(select_t, times(select, independence_means()));
  double partition = log_partition(rule, theta, prob);
  const int max_steps = 25;
  for (int step = 0; step < max_steps; ++step) {
    const Moments moments = get_moments(rule, prob);
    const Eigen::MatrixXd excess =
      times(select, moments.mean - independence_means());
    const Eigen::VectorXd direction = times(
      select_t, solve(times(select, times(moments.cov, select_t)), excess));
    const double decrement = direction.dot(moments.mean - independence_means());
    if (!(decrement > 1e-20)) {
      return (decrement >= 0.0) ? partition : failed;
    }
    const double current = partition - target.dot(theta);
    Eigen::VectorXd candidate;
    bool improved = false;
    for (double size = 1.0; !improved && (size > 1e-3); size /= 2.0) {
      candidate = theta - size * direction;
      partition = log_partition(rule, candidate, prob);
      improved = (partition - target.dot(candidate) <=
                  current - 1e-4 * size * decrement) ||
                 (decrement < 1e-10);
    }
    if (!improved) {
      return failed;
    }
    theta = candidate;
  }
  return failed;
}

//! @brief Penalized maximum likelihood.
//!
//! @details Minimizes the negative mean log-likelihood plus the penalty
//! \f$ (3 m / n) (\sum_{jk} (j + k)^3 \theta_{jk}^2 + \sum_a \beta_a^2)
//! \f$, with \f$ m \f$ the multiplier. The problem is convex for continuous
//! variables.
//!
//! An observation of a discrete variable contributes the probability of the
//! interval it stands for. Such intervals say nothing about the margin within
//! them, which is uniform: the means of \f$ H_1, \dots, H_8 \f$ in that
//! argument are held at their values under independence, and the parameters
//! serving these constraints are neither penalized nor counted. For the
//! derivations see `docs/atoms8/atoms8.tex`.
//!
//! @param data The observations.
//! @param method Not used by this family.
//! @param mult The multiplier \f$ m \f$ of the penalty.
//! @param grid_size Not used by this family.
//! @param weights Weights for the observations.
inline void
Atoms8Bicop::fit(const Eigen::MatrixXd& data,
                 std::string method,
                 double mult,
                 size_t grid_size,
                 const Eigen::VectorXd& weights)
{
  // fitted in its own order, so that a pair and its flip are the same fit
  if (tools_stats::swaps_pair(data)) {
    Eigen::MatrixXd swapped = data;
    swapped.col(0).swap(swapped.col(1));
    if (swapped.cols() == 4) {
      swapped.col(2).swap(swapped.col(3));
    }
    std::swap(var_types_[0], var_types_[1]);
    fit(swapped, method, mult, grid_size, weights);
    std::swap(var_types_[0], var_types_[1]);
    flip();
    return;
  }

  // the shapes whose means are held fixed are those of a discrete argument
  const bool discrete[2] = { var_types_[0] == "d", var_types_[1] == "d" };
  const bool any_discrete = discrete[0] || discrete[1];
  const Eigen::MatrixXd fixed = pick_shapes(discrete[0], discrete[1], false);
  const Eigen::MatrixXd free = pick_shapes(discrete[0], discrete[1], true);

  // the penalty is `ridge / 2` times the squares of the parameters
  const double n =
    (weights.size() > 0) ? weights.sum() : static_cast<double>(data.rows());
  Eigen::VectorXd ridge = Eigen::VectorXd::Ones(n_pars);
  for (Eigen::Index p = 0; p < n_poly; ++p) {
    const auto [j, k] = degrees()[static_cast<size_t>(p)];
    ridge(p) = std::pow(static_cast<double>(j + k), 3);
  }
  ridge -= Eigen::VectorXd(cross(fixed, times(fixed, ridge)));
  ridge *= 6.0 * mult / n;

  Rectangles rectangles;
  Eigen::VectorXd means;
  if (any_discrete) {
    rectangles = find_rectangles(data, weights);
  } else {
    means = mean_shapes(data, weights);
  }

  // a value of the parameters, with everything that depends on it
  struct State
  {
    Eigen::VectorXd theta;
    double value; // of the objective
    Eigen::MatrixXd prob;
    Moments observed;
  };
  int level = 0;
  auto evaluate = [&](const Eigen::VectorXd& theta) {
    const Quadrature& rule = get_quadrature(level);
    State state;
    state.theta = theta;
    double fitted;
    if (any_discrete) {
      state.value = center_shapes(rule, fixed, state.theta, state.prob);
      if (!std::isfinite(state.value)) {
        return state;
      }
      fitted = conditional_moments(rectangles, state.theta, state.observed);
    } else {
      state.value = log_partition(rule, state.theta, state.prob);
      state.observed.mean = means;
      fitted = means.dot(theta);
    }
    state.value += 0.5 * ridge.dot(state.theta.cwiseAbs2()) - fitted;
    return state;
  };

  // from independence or the Gaussian copula with the correlation of the
  // normal scores, whichever is better
  State state = evaluate(Eigen::VectorXd::Zero(n_pars));
  {
    const double rho = std::min(
      std::max(hermite_coefficients(state.observed.mean)(1, 1), -0.99), 0.99);
    Eigen::MatrixXd coef = Eigen::MatrixXd::Zero(n_hermite, n_hermite);
    coef(1, 1) = rho / (1.0 - rho * rho);
    coef(0, 2) = -rho * coef(1, 1) / std::sqrt(2.0);
    coef(2, 0) = coef(0, 2);
    Eigen::VectorXd theta = Eigen::VectorXd::Zero(n_pars);
    for (Eigen::Index p = 0; p < n_poly; ++p) {
      const auto [j, k] = degrees()[static_cast<size_t>(p)];
      theta(p) = coef(j, k);
    }
    State gaussian = evaluate(theta);
    if (gaussian.value < state.value) {
      state = std::move(gaussian);
    }
  }

  // Newton steps with the expected information, damped where it promises more
  // than the objective gives
  const double tolerance = any_discrete ? 1e-4 / n : 1e-10;
  const int max_steps = 200;
  double damping = 0.0;
  Moments model;
  for (int step = 0; step < max_steps; ++step) {
    model = get_moments(get_quadrature(level), state.prob);
    const Eigen::MatrixXd tangent = tangent_space(fixed, free, model.cov);
    const Eigen::MatrixXd complete =
      project(tangent, model.cov, Eigen::VectorXd::Zero(n_pars));
    // intervals inform about the shapes as far as their conditional means
    // differ between them
    const Eigen::MatrixXd hessian =
      project(tangent, any_discrete ? state.observed.cov : model.cov, ridge);
    const Eigen::VectorXd slope =
      model.mean - state.observed.mean + ridge.cwiseProduct(state.theta);
    const Eigen::VectorXd gradient = cross(tangent, slope);

    // about twice what is left to gain
    if (gradient.dot(solve(hessian, gradient).col(0)) < tolerance) {
      const double value = state.value;
      if (level < 2) {
        // does a finer rule see the same objective?
        ++level;
        State finer = evaluate(state.theta);
        if (std::isfinite(finer.value)) {
          state = std::move(finer);
          if (std::fabs(state.value - value) > 1e-7) {
            continue;
          }
        }
      }
      break;
    }

    bool improved = false;
    while (!improved && (damping < 1e10)) {
      const Eigen::VectorXd change =
        solve(hessian + damping * complete, gradient);
      const Eigen::VectorXd step_back = times(tangent, change);
      State candidate = evaluate(state.theta - step_back);
      // the improvement as a share of the one the quadratic model predicts
      const Eigen::VectorXd bend = times(hessian, change);
      const double share = (state.value - candidate.value) /
                           (gradient.dot(change) - 0.5 * change.dot(bend));
      improved = share > 1e-4;
      if (improved) {
        state = std::move(candidate);
      }
      if (!(share > 0.5)) {
        damping = std::max(4.0 * damping, 0.1);
      } else if (share > 0.9) {
        damping = (damping > 1e-2) ? damping / 4.0 : 0.0;
      }
    }
    if (!improved) {
      break;
    }
  }

  // The effective number of parameters, `tr(H^{-1} I)` for the information `I`
  // and the Hessian `H`. The shapes of one argument alone are left out: the
  // margins of the copula are uniform whatever their parameters.
  const Eigen::MatrixXd tangent = tangent_space(
    pick_shapes(true, true, false), pick_shapes(true, true, true), model.cov);
  const Eigen::MatrixXd& information =
    any_discrete ? state.observed.cov : model.cov;
  npars_ = solve(project(tangent, information, ridge),
                 project(tangent, information, Eigen::VectorXd::Zero(n_pars)))
             .trace();

  theta_ = state.theta;
  interp_grid_ = make_grid(theta_);
  set_loglik(loglik(data, weights));
}
//! @}
}

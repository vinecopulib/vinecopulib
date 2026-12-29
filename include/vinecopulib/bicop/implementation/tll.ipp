// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <cmath>
#include <limits>
#include <numeric>
#include <vinecopulib/bicop/family.hpp>
#include <vinecopulib/misc/tools_interpolation.hpp>
#include <vinecopulib/misc/tools_stats.hpp>
#include <wdm/eigen.hpp>

namespace vinecopulib {
inline TllBicop::TllBicop()
{
  family_ = BicopFamily::tll;
}

inline Eigen::VectorXd
TllBicop::gaussian_kernel_2d(const Eigen::MatrixXd& x)
{
  return tools_stats::dnorm(x).rowwise().prod();
}

//! What a fit adds where the data do not resolve it: to the variances of the
//! local covariance, in squared bandwidths, and to the copula density.
//!
//! @details The square root of the machine epsilon. It changes a resolved fit
//! by about as much as it leaves of the rounding errors in an unresolved one.
inline double
TllBicop::regularization()
{
  return std::sqrt(std::numeric_limits<double>::epsilon());
}

//! selects the bandwidth matrix for local líkelihood estimator (covariance
//! times appropriate factor).
//!
//! @param x The pseudo-observations on the standard normal scale.
//! @param method Order of local polynomial approximation.
//! @param weights Vector of weights for the observations.
//! @param observations The observations as recorded, to find repeated ones.
inline Eigen::Matrix2d
TllBicop::select_bandwidth(const Eigen::MatrixXd& x,
                           const std::string& method,
                           const Eigen::VectorXd& weights,
                           const Eigen::MatrixXd& observations)
{
  size_t n = x.rows();
  double cor = wdm::wdm(x, "cor", weights)(0, 1);
  cor = std::min(std::max(cor, -0.95), 0.95);
  Eigen::Matrix2d cov = Eigen::MatrixXd::Identity(2, 2);
  cov(0, 1) = cor;
  cov(1, 0) = cor;

  double mult;
  if (method == "constant") {
    mult = std::pow(n, -1.0 / 3.0);
  } else {
    double degree;
    if (method == "linear") {
      degree = 1.0;
    } else {
      degree = 2.0;
    }
    mult = 1.5 * std::pow(n, -1.0 / (2.0 * degree + 1.0));
  }
  Eigen::VectorXd w =
    Eigen::VectorXd::Constant(n, 1.0 / static_cast<double>(n));
  if (weights.size() > 0) {
    w = weights / weights.sum();
  }
  // the sum of the squared weights of the draws: rows that repeat each other
  // are one draw, unless both variables are discrete and ties are natural
  const bool ties_are_draws = (var_types_[0] == "d") && (var_types_[1] == "d");
  const double noise =
    w.dot(ties_are_draws
            ? w
            : multiplicity(observations, tools_stats::default_soft_scale(), w));
  // the squared bandwidth that minimizes the integrated squared error is
  // proportional to the curvature to the power of -1/3
  const double curvature = tools_stats::relative_curvature(x, cor, w, noise);
  const double scale = 1.15 * std::pow(std::max(1.0, curvature), -1.0 / 3.0);

  return mult * cov * scale;
}

//! calculates the cholesky root of a 2x2 matrix.
inline Eigen::Matrix2d
chol22(const Eigen::Matrix2d& B)
{

  Eigen::Matrix2d rB;

  rB(0, 0) = std::sqrt(B(0, 0));
  rB(0, 1) = 0.0;
  rB(1, 0) = B(1, 0) / rB(0, 0);
  rB(1, 1) = std::sqrt(B(1, 1) - rB(1, 0) * rB(1, 0));

  return rB;
}

//! evaluates local likelihood density estimate.
//!
//! @details In the coordinates whitened by the bandwidth, let `f0` be the
//! kernel density estimate and `mu` and `S` the kernel-weighted mean and
//! covariance of the observations around an evaluation point. The estimate is
//! `f0` (constant), `f0 * exp(-mu' mu / 2)` (linear) or
//! `f0 * exp(-mu' S^{-1} mu / 2) / sqrt(det S)` (quadratic); see
//! `docs/tll/tll_and_interpolation.tex`.
//!
//! `S` includes the `regularization()`, as if every observation were a normal
//! distribution of that variance. It is therefore never singular, not even
//! where the observations lie on a line or in a single point.
//!
//! @param x Evaluation points.
//! @param x_data Observations.
//! @param B Bandwidth matrix.
//! @param method Order of local polynomial approximation; either `"constant"`,
//!   `"linear"`, or `"quadratic"`.
//! @param weights Vector of weights for the observations
//! @return The estimated density at the evaluation points, and what
//!   `count_parameters()` needs of the local fits.
inline TllBicop::LocalFit
TllBicop::fit_local_likelihood(const Eigen::MatrixXd& x,
                               const Eigen::MatrixXd& x_data,
                               const Eigen::Matrix2d& B,
                               const std::string& method,
                               const Eigen::VectorXd& weights)
{
  size_t m = x.rows();      // number of evaluation points
  size_t n = x_data.rows(); // number of observations

  // pre-calculate inverse root of bandwidth matrix and determinant
  Eigen::Matrix2d irB = chol22(B).inverse();
  double det_irB = irB.determinant();

  // de-correlate data by applying B^{-1/2}; the bandwidth is then the identity
  Eigen::MatrixXd z = (irB * x.transpose()).transpose();
  Eigen::MatrixXd z_data = (irB * x_data.transpose()).transpose();

  LocalFit res{ z,
                z_data,
                Eigen::VectorXd(m),
                Eigen::VectorXd(m),
                Eigen::MatrixXd::Zero(m, 2),
                std::vector<Eigen::Matrix2d>(m, Eigen::Matrix2d::Zero()) };
  Eigen::VectorXd kernels(n);
  const double kernel0 = gaussian_kernel_2d(Eigen::MatrixXd::Zero(1, 2))(0);
  Eigen::Vector2d mu = Eigen::Vector2d::Zero();
  Eigen::Matrix2d S = Eigen::Matrix2d::Identity();
  Eigen::MatrixXd zz(n, 2);
  for (size_t k = 0; k < m; ++k) {
    zz = z_data.rowwise() - z.row(k);
    kernels = gaussian_kernel_2d(zz) * det_irB;
    if (weights.size() > 0)
      kernels = kernels.cwiseProduct(weights);
    res.density(k) = kernels.mean();
    res.mass(k) = kernels.sum() / (kernel0 * det_irB);
    if (method != "constant") {
      mu = zz.transpose() * kernels / kernels.sum();
      if (method == "quadratic") {
        zz.rowwise() -= mu.transpose();
        S = zz.transpose() * (zz.array().colwise() * kernels.array()).matrix() /
            kernels.sum();
        S.diagonal().array() += regularization();
      }
      double factor =
        std::exp(-0.5 * double(mu.transpose() * S.inverse() * mu)) /
        std::sqrt(S.determinant());
      if (!(std::isfinite)(factor)) {
        // no observation carries any weight, or negative weights leave no
        // positive definite covariance
        factor = 0.0;
      }
      res.density(k) *= factor;
      res.mean.row(k) = mu;
      if (method == "quadratic") {
        res.precision[k] = S.inverse();
      }
    }
  }

  if (weights.size() > 0) {
    // estimate can be negative if negative weights are used
    res.density = res.density.array().max(0.0);
  }

  return res;
}

//! The effective number of parameters of a fit.
//!
//! @details The share of an observation in an estimate is the derivative of the
//! logarithm of the estimate with respect to the logarithm of the weight of the
//! observation; the number of parameters is the sum of the shares the
//! observations have in their own fitted values. A fitted value interpolates
//! between four grid points, so the share in it is an average of the shares in
//! the values there. The latter are `k` (constant), `k * (1 - mu'd)` (linear)
//! or `k * (1 - p'd + ((p'd)^2 - p'Cp - d'S^{-1}d + tr(S^{-1}C)) / 2)`
//! (quadratic), with `k` the kernel of the observation relative to the sum of
//! all kernels, `mu` and `S` as in `fit_local_likelihood()`, `C` the part of
//! `S` that comes from the data, `p = S^{-1} mu`, and `d` the offset of the
//! observation from the kernel-weighted mean.
//!
//! @param fit The local fits at all pairs of grid points.
//! @param c The estimate on the copula scale there.
//! @param floor What is added to the estimate everywhere.
//! @param grid_points The grid points, on the copula scale.
//! @param u The observations, on the copula scale.
//! @param method Order of local polynomial approximation.
//! @param weights Vector of weights for the observations.
inline double
TllBicop::count_parameters(const LocalFit& fit,
                           const Eigen::VectorXd& c,
                           double floor,
                           const Eigen::VectorXd& grid_points,
                           const Eigen::MatrixXd& u,
                           const std::string& method,
                           const Eigen::VectorXd& weights)
{
  const Eigen::Index m = grid_points.size();
  // the outermost grid points stand for the bounds of the unit interval
  Eigen::VectorXd knots = grid_points;
  knots(0) = 0.0;
  knots(m - 1) = 1.0;

  double total = 0.0;
  for (Eigen::Index i = 0; i < u.rows(); ++i) {
    Eigen::Index cell[2];
    double upper[2];
    for (Eigen::Index j = 0; j < 2; ++j) {
      const auto above =
        std::upper_bound(knots.data() + 1, knots.data() + m - 1, u(i, j));
      cell[j] = above - knots.data() - 1;
      upper[j] = (u(i, j) - knots(cell[j])) / (*above - knots(cell[j]));
    }
    double own = 0.0;
    double all = floor;
    for (Eigen::Index corner = 0; corner < 4; ++corner) {
      const Eigen::Index a = corner / 2;
      const Eigen::Index b = corner % 2;
      const Eigen::Index k = (cell[0] + a) * m + cell[1] + b;
      const double value = c(k) * (a == 1 ? upper[0] : 1.0 - upper[0]) *
                           (b == 1 ? upper[1] : 1.0 - upper[1]);
      all += value;
      if (fit.mass(k) == 0.0) {
        continue;
      }
      const Eigen::Vector2d offset = fit.data.row(i) - fit.points.row(k);
      double share = std::exp(-0.5 * offset.squaredNorm()) / fit.mass(k);
      if (weights.size() > 0) {
        share *= weights(i);
      }
      const Eigen::Vector2d mu = fit.mean.row(k);
      const Eigen::Vector2d d = offset - mu;
      if (method == "linear") {
        share *= 1.0 - mu.dot(d);
      } else if (method == "quadratic") {
        const Eigen::Matrix2d& inv = fit.precision[k];
        const Eigen::Vector2d p = inv * mu;
        const double pd = p.dot(d);
        const double pcp = p.dot(mu) - regularization() * p.squaredNorm();
        const double trace = 2.0 - regularization() * inv.trace();
        share *= 1.0 - pd + 0.5 * (pd * pd - pcp - d.dot(inv * d) + trace);
      }
      own += value * share;
    }
    total += own / all;
  }
  return total;
}

//! The weight of the points close to each point, counted continuously:
//! \f$ m_i = \sum_j w_j e^{-\|x_i - x_j\|^2 / (2 s^2)} \f$.
//!
//! @param x Points, one per row.
//! @param scale The distance \f$ s \f$.
//! @param weights Weights of the points.
inline Eigen::VectorXd
TllBicop::multiplicity(const Eigen::MatrixXd& x,
                       double scale,
                       const Eigen::VectorXd& weights)
{
  const Eigen::Index n = x.rows();
  std::vector<Eigen::Index> order(static_cast<size_t>(n));
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](Eigen::Index a, Eigen::Index b) {
    if (x(a, 0) != x(b, 0)) {
      return x(a, 0) < x(b, 0);
    }
    if (x(a, 1) != x(b, 1)) {
      return x(a, 1) < x(b, 1);
    }
    return a < b;
  });
  // the distinct points in that order, and the weight of each
  std::vector<Eigen::Index> point;
  std::vector<double> copies;
  std::vector<size_t> distinct(static_cast<size_t>(n));
  for (const Eigen::Index i : order) {
    if (point.empty() || (x(i, 0) != x(point.back(), 0)) ||
        (x(i, 1) != x(point.back(), 1))) {
      point.push_back(i);
      copies.push_back(0.0);
    }
    copies.back() += weights(i);
    distinct[static_cast<size_t>(i)] = point.size() - 1;
  }
  // where the run of distinct points sharing a first coordinate ends
  std::vector<size_t> run_end(point.size());
  for (size_t a = point.size(); a-- > 0;) {
    run_end[a] =
      ((a + 1 < point.size()) && (x(point[a + 1], 0) == x(point[a], 0)))
        ? run_end[a + 1]
        : a + 1;
  }
  const double reach = 9.0 * scale;
  std::vector<double> count(copies);
  for (size_t a = 0; a < point.size(); ++a) {
    const Eigen::Index i = point[a];
    for (size_t b = a + 1; b < point.size(); ++b) {
      const Eigen::Index j = point[b];
      if (x(j, 0) - x(i, 0) > reach) {
        break;
      }
      if (x(j, 1) - x(i, 1) > reach) {
        // the rest of this run is further still, in its second coordinate
        b = run_end[b] - 1;
        continue;
      }
      const double d2 = (x.row(i) - x.row(j)).squaredNorm() / (scale * scale);
      const double kernel = std::exp(-0.5 * d2);
      count[a] += copies[b] * kernel;
      count[b] += copies[a] * kernel;
    }
  }
  Eigen::VectorXd out(n);
  for (Eigen::Index i = 0; i < n; ++i) {
    out(i) = count[distinct[static_cast<size_t>(i)]];
  }
  return out;
}

inline void
TllBicop::fit(const Eigen::MatrixXd& data,
              std::string method,
              double mult,
              size_t grid_size,
              const Eigen::VectorXd& weights)
{
  using namespace tools_interpolation;

  // fitted in its own order and transposed back: a pair and its flip are the
  // same fit, bit for bit
  if (tools_stats::swaps_pair(data)) {
    Eigen::MatrixXd swapped = data;
    swapped.col(0).swap(swapped.col(1));
    if (swapped.cols() == 4) {
      swapped.col(2).swap(swapped.col(3));
    }
    std::swap(var_types_[0], var_types_[1]);
    fit(swapped, method, mult, grid_size, weights);
    std::swap(var_types_[0], var_types_[1]);
    interp_grid_->flip();
    return;
  }

  // construct default grid (equally spaced on Gaussian scale)
  auto grid_points = this->make_normal_grid(grid_size);

  // expand the interpolation grid; a matrix with two columns where each row
  // contains one combination of the grid points
  auto grid_2d = tools_eigen::expand_grid(grid_points);

  // transform evaluation grid and data by inverse Gaussian cdf
  Eigen::MatrixXd z = tools_stats::qnorm(grid_2d);

  bool discrete = (var_types_[0] == "d") || (var_types_[1] == "d");
  // ties broken at random; on a discrete edge, soft ranks
  Eigen::MatrixXd psobs = tools_stats::pair_soft_pseudo_obs(
    data, weights, discrete ? tools_stats::default_soft_scale() : 0.0);
  Eigen::MatrixXd z_data = tools_stats::qnorm(psobs);

  // the observations as recorded, at mid ranks if discrete
  Eigen::MatrixXd observations = data.leftCols(2);
  if (discrete) {
    observations = 0.5 * (observations + data.rightCols(2));
  }

  // find bandwidth matrix
  Eigen::Matrix2d B = select_bandwidth(z_data, method, weights, observations);
  B *= mult;

  // find latent sample in case observations are discrete
  if (discrete) {
    psobs =
      tools_stats::find_latent_sample(data, std::pow(B(0, 0) * B(1, 1), 0.25));
    z_data = tools_stats::qnorm(psobs);
  }

  // compute the density estimator
  const LocalFit ll_fit = fit_local_likelihood(z, z_data, B, method, weights);

  // transform density estimate to copula scale
  Eigen::VectorXd c =
    ll_fit.density.cwiseQuotient(tools_stats::dnorm(z).rowwise().prod());
  // store values in mxm grid
  Eigen::MatrixXd values(grid_size, grid_size);
  values =
    Eigen::Map<Eigen::MatrixXd>(c.data(), grid_size, grid_size).transpose();
  // mixed with independence: a line of the grid without data nearby becomes
  // uniform, and only a positive grid can always be scaled to uniform margins;
  // the estimate has the mean weight as its mass, not one if rows were dropped
  const double mass = (weights.size() > 0) ? weights.mean() : 1.0;
  const double floor = regularization() * mass;
  values.array() += floor;

  // create interpolation grid
  interp_grid_ = std::make_shared<InterpolationGrid>(grid_points, values);

  npars_ = count_parameters(
    ll_fit, c, floor, grid_points, observations, method, weights);
  npars_ = std::max(npars_, 1.0);
  set_loglik(pdf(data).array().log().sum());
}
}

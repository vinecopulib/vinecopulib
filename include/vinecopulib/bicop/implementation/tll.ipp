// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>
#include <vinecopulib/bicop/family.hpp>
#include <vinecopulib/misc/tools_interpolation.hpp>
#include <vinecopulib/misc/tools_stats.hpp>
#include <wdm/eigen.hpp>

namespace vinecopulib {
inline TllBicop::TllBicop()
{
  family_ = BicopFamily::tll;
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

//! selects the bandwidth matrix for local likelihood estimator (covariance
//! times appropriate factor).
//!
//! @param x The pseudo-observations on the standard normal scale.
//! @param method Order of local polynomial approximation.
//! @param weights Vector of weights for the observations.
//! @param observations The observations as recorded, to find repeated ones.
//! @param order Their order in the first variable, if known.
inline Eigen::Matrix2d
TllBicop::select_bandwidth(const Eigen::MatrixXd& x,
                           const std::string& method,
                           const Eigen::VectorXd& weights,
                           const Eigen::MatrixXd& observations,
                           const Eigen::VectorXi& order)
{
  double cor = wdm::wdm(x, "cor", weights)(0, 1);
  cor = std::min(std::max(cor, -0.95), 0.95);
  Eigen::Matrix2d cov = Eigen::MatrixXd::Identity(2, 2);
  cov(0, 1) = cor;
  cov(1, 0) = cor;

  const Eigen::VectorXd w = tools_stats::normalize_weights(x.rows(), weights);
  // the effective sample size: with weights, fewer than there are rows
  const double n = 1.0 / w.squaredNorm();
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
  // rows that repeat each other are one draw, unless both variables are
  // discrete: ties are natural then
  const bool discrete = (var_types_[0] == "d") && (var_types_[1] == "d");
  const double noise = w.dot(
    discrete ? w
             : multiplicity(
                 observations, tools_stats::default_soft_scale(), w, order));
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

//! the kernel-weighted moments of the observations around each grid point.
//!
//! @details The observations are grouped into square tiles in the coordinates
//! whitened by the bandwidth. With `v` the offset of an observation from the
//! center of its tile and `e` that of a grid point, the kernel is
//! `exp(-|v|^2 / 2) * exp(-|e|^2 / 2) * exp(v'e)`, and `exp(v'e)` is a factor
//! for the first node times a factor for the second one. The sums over a tile
//! are therefore products of two matrices with one row per observation and one
//! column per node.
//!
//! @param nodes Nodes of the grid in each coordinate, ascending and equally
//!   spaced.
//! @param x_data Observations.
//! @param root Lower triangular root of the bandwidth matrix.
//! @param order Degree of the local polynomial; the mean is only computed from
//!   degree one on, the scatter from degree two on.
//! @param weights Optional weights for the observations.
//! @return The moments, zero where no observation is near.
inline TllBicop::LocalMoments
TllBicop::local_moments(const Eigen::VectorXd& nodes,
                        const Eigen::MatrixXd& x_data,
                        const Eigen::Matrix2d& root,
                        int order,
                        const Eigen::VectorXd& weights)
{
  using Eigen::Index;
  const Index m = nodes.size();
  const double step = (nodes(m - 1) - nodes(0)) / static_cast<double>(m - 1);
  if (!(step > 0.0) ||
      !((nodes - Eigen::VectorXd::LinSpaced(m, nodes(0), nodes(m - 1)))
          .cwiseAbs()
          .maxCoeff() <= 1e-8 * step)) {
    throw std::runtime_error("nodes must be ascending and equally spaced.");
  }

  // The width of a tile in bandwidths: second moments lose digits to the offset
  // from the center, so they get narrower tiles. The reach from the center
  // covers all grid points within ten bandwidths of an observation.
  const double width = (order == 2) ? 3.0 : 6.0;
  const double reach = 10.0 + width / std::sqrt(2.0);

  // the whitened observations, grouped by tile
  const Eigen::Matrix2d irB = root.inverse();
  const Eigen::ArrayX2d y = x_data * irB.transpose();
  std::map<std::pair<double, double>, std::vector<Index>> tiles;
  for (Index i = 0; i < y.rows(); ++i) {
    tiles[{ std::floor(y(i, 0) / width), std::floor(y(i, 1) / width) }]
      .push_back(i);
  }

  // the first node within `radius` of `center` and the number of them
  const auto nodes_near = [&](double center, double radius) {
    const double* end = nodes.data() + m;
    const double* lo = std::lower_bound(nodes.data(), end, center - radius);
    const double* hi = std::upper_bound(lo, end, center + radius);
    return std::pair<Index, Index>(lo - nodes.data(), hi - lo);
  };
  // the columns `exp((offset + j * step) * slope)`, by repeated multiplication
  const auto fill =
    [step](auto&& columns, double offset, const Eigen::ArrayXd& slope) {
      const Eigen::ArrayXd ratio = (step * slope).exp();
      columns.col(0) = (offset * slope).exp();
      for (Index j = 1; j < columns.cols(); ++j) {
        columns.col(j) = columns.col(j - 1) * ratio;
      }
    };

  // the moments 1, v1, v2, v1^2, v1 v2, v2^2 up to the order of the fit, and
  // the unweighted kernel in front of them when there are weights
  const Index first = (weights.size() > 0) ? 1 : 0;
  const Index n_moments = first + (order + 1) * (order + 2) / 2;
  const Eigen::ArrayXXd zero = Eigen::ArrayXXd::Zero(m, m);
  LocalMoments moments{ zero, zero, zero, zero, zero, zero, zero };

  // in batches that fit the cache, each with the center of its own range; the
  // two factors share one buffer, as allocating them anew costs more than
  // filling them in small samples
  const size_t batch = 512;
  Eigen::ArrayXd buffer(static_cast<Index>(batch) * m * (1 + n_moments));
  Eigen::MatrixXd products;
  for (const auto& tile : tiles) {
    const std::vector<Index>& members = tile.second;
    for (size_t from = 0; from < members.size(); from += batch) {
      const auto len =
        static_cast<Index>(std::min(batch, members.size() - from));
      Eigen::ArrayX2d v(len, 2);
      Eigen::ArrayXd w(len);
      for (Index i = 0; i < len; ++i) {
        const Index obs = members[from + static_cast<size_t>(i)];
        v.row(i) = y.row(obs);
        w(i) = (first == 1) ? weights(obs) : 1.0;
      }
      const Eigen::Vector2d center =
        0.5 * (v.colwise().minCoeff() + v.colwise().maxCoeff());
      v.rowwise() -= center.transpose().array();

      // the center on the scale of the nodes, and the nodes within reach
      const Eigen::Vector2d x = root * center;
      const auto [a0, na] = nodes_near(x(0), reach * root.row(0).norm());
      const auto [b0, nb] = nodes_near(x(1), reach * root.row(1).norm());
      if ((na == 0) || (nb == 0)) {
        continue;
      }

      // `left * right` is `exp(v'e - |v|^2 / 2)`
      const Eigen::ArrayX2d slope = v.matrix() * irB;
      Eigen::Map<Eigen::ArrayXXd> left(buffer.data(), len, na);
      Eigen::Map<Eigen::ArrayXXd> right(
        buffer.data() + left.size(), len, n_moments * nb);
      const auto moment = [&, nb = nb](Index k) {
        return right.middleCols(k * nb, nb);
      };
      fill(left, nodes(a0) - x(0), slope.col(0));
      fill(moment(0), nodes(b0) - x(1), slope.col(1));
      moment(0).colwise() *= (-0.5 * v.square().rowwise().sum()).exp().eval();
      if (first == 1) {
        moment(1) = moment(0).colwise() * w;
      }
      if (order >= 1) {
        moment(first + 1) = moment(first).colwise() * v.col(0);
        moment(first + 2) = moment(first).colwise() * v.col(1);
      }
      if (order == 2) {
        moment(first + 3) = moment(first + 1).colwise() * v.col(0);
        moment(first + 4) = moment(first + 1).colwise() * v.col(1);
        moment(first + 5) = moment(first + 2).colwise() * v.col(1);
      }
      products.noalias() = right.matrix().transpose() * left.matrix();

      // the kernel at the nodes for an observation at the center; squared,
      // because the vectorized exponential does not underflow
      Eigen::ArrayXXd e1(nb, na);
      Eigen::ArrayXXd e2(nb, na);
      for (Index a = 0; a < na; ++a) {
        const double offset = nodes(a0 + a) - x(0);
        e1.col(a).setConstant(irB(0, 0) * offset);
        e2.col(a) = irB(1, 0) * offset +
                    irB(1, 1) * (nodes.segment(b0, nb).array() - x(1));
      }
      const Eigen::ArrayXXd scale =
        (-0.25 * (e1.square() + e2.square())).exp().square();

      // combine with the moments of the batches before
      const auto sum = [&, nb = nb](Index k) {
        return scale * products.middleRows(k * nb, nb).array();
      };
      const auto at = [a0 = a0, na = na, b0 = b0, nb = nb](auto& all) {
        return all.block(b0, a0, nb, na);
      };
      const Eigen::ArrayXXd s = sum(first);
      if (order >= 1) {
        const Eigen::ArrayXXd before = at(moments.weight);
        const Eigen::ArrayXXd share = (s != 0.0).select(s / (before + s), 0.0);
        const Eigen::ArrayXXd mean1 =
          (s != 0.0).select(sum(first + 1) / s, 0.0);
        const Eigen::ArrayXXd mean2 =
          (s != 0.0).select(sum(first + 2) / s, 0.0);
        const Eigen::ArrayXXd shift1 = mean1 - e1 - at(moments.mean1);
        const Eigen::ArrayXXd shift2 = mean2 - e2 - at(moments.mean2);
        at(moments.mean1) += share * shift1;
        at(moments.mean2) += share * shift2;
        if (order == 2) {
          at(moments.scatter11) += sum(first + 3) - s * mean1.square() +
                                   before * share * shift1.square();
          at(moments.scatter12) += sum(first + 4) - s * mean1 * mean2 +
                                   before * share * shift1 * shift2;
          at(moments.scatter22) += sum(first + 5) - s * mean2.square() +
                                   before * share * shift2.square();
        }
      }
      at(moments.kernel) += sum(0);
      at(moments.weight) += s;
    }
  }
  return moments;
}

//! evaluates the local likelihood density estimate on a grid.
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
//! With `t` the quadratic form in the exponent and `K` the sum of the kernel,
//! scaled to one at zero, the influence is `1 / K` (constant), `(1 + t) / K`
//! (linear) or `(2 + t^2 / 2) / K` (quadratic).
//!
//! The kernel is only summed over observations nearby, which include all within
//! ten bandwidths. A grid point without any gets an estimate of zero and an
//! infinite influence.
//!
//! @param nodes Nodes of the grid in each coordinate, ascending and equally
//!   spaced; the estimate is evaluated at every pair `(nodes(a), nodes(b))`.
//! @param x_data Observations.
//! @param B Bandwidth matrix.
//! @param method Order of local polynomial approximation; either `"constant"`,
//!   `"linear"`, or `"quadratic"`.
//! @param weights Vector of weights for the observations
//! @return a two-column matrix with one row per pair of nodes, in the order of
//!    `tools_eigen::expand_grid()`; first column is estimated density, second
//!    column is influence of evaluation point.
inline Eigen::MatrixXd
TllBicop::fit_local_likelihood(const Eigen::VectorXd& nodes,
                               const Eigen::MatrixXd& x_data,
                               const Eigen::Matrix2d& B,
                               const std::string& method,
                               const Eigen::VectorXd& weights)
{
  const Eigen::Index m = nodes.size();
  const auto n = static_cast<double>(x_data.rows());
  const int order = (method == "constant") ? 0 : ((method == "linear") ? 1 : 2);
  const Eigen::Matrix2d root = chol22(B);
  const double det_irB = 1.0 / root.determinant();
  const auto moments = local_moments(nodes, x_data, root, order, weights);

  static constexpr double inv_two_pi = 0.15915494309189533577;
  const double inf = std::numeric_limits<double>::infinity();
  Eigen::MatrixXd res(m * m, 2);
  for (Eigen::Index k = 0; k < m * m; ++k) {
    const Eigen::Vector2d mu(moments.mean1(k), moments.mean2(k));
    double factor = 1.0;
    double growth = 1.0;
    if (order == 1) {
      const double t = mu.squaredNorm();
      factor = std::exp(-0.5 * t);
      growth = 1.0 + t;
    } else if (order == 2) {
      Eigen::Matrix2d S;
      S << moments.scatter11(k), moments.scatter12(k), moments.scatter12(k),
        moments.scatter22(k);
      S /= moments.weight(k);
      S.diagonal().array() += regularization();
      const double t = mu.dot(S.inverse() * mu);
      factor = std::exp(-0.5 * t) / std::sqrt(S.determinant());
      if (!(std::isfinite)(factor)) {
        // no observation carries any weight, or negative weights leave no
        // positive definite covariance
        factor = 0.0;
      }
      growth = 2.0 + 0.5 * t * t;
    }
    // negative weights can make the estimate negative
    const double f0 = moments.weight(k) * inv_two_pi * det_irB / n;
    res(k, 0) = std::max(f0 * factor, 0.0);
    // the kernel is one at zero, and the weights cancel
    res(k, 1) = (moments.weight(k) == 0.0) ? inf : growth / moments.kernel(k);
  }

  return res;
}

//! The weight of the points close to each point, counted continuously:
//! \f$ m_i = \sum_j w_j e^{-\|x_i - x_j\|^2 / (2 s^2)} \f$.
//!
//! @param x Points, one per row.
//! @param scale The distance \f$ s \f$.
//! @param weights Weights of the points.
//! @param order The order of the points in the first coordinate, if known.
inline Eigen::VectorXd
TllBicop::multiplicity(const Eigen::MatrixXd& x,
                       double scale,
                       const Eigen::VectorXd& weights,
                       Eigen::VectorXi order)
{
  const Eigen::Index n = x.rows();
  if (order.size() == 0) {
    order.setLinSpaced(n, 0, static_cast<int>(n) - 1);
  }
  const auto before = [&](int a, int b) {
    if (x(a, 0) != x(b, 0)) {
      return x(a, 0) < x(b, 0);
    }
    if (x(a, 1) != x(b, 1)) {
      return x(a, 1) < x(b, 1);
    }
    return a < b;
  };
  if (!std::is_sorted(order.begin(), order.end(), before)) {
    std::sort(order.begin(), order.end(), before);
  }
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

  // the nodes the density is estimated at (equally spaced on the normal
  // scale) and the grid points it is interpolated between (their images on
  // the copula scale)
  const Eigen::VectorXd nodes = make_normal_nodes(grid_size);
  const Eigen::VectorXd grid_points = tools_stats::pnorm(nodes);

  const Eigen::Index n_obs =
    (weights.size() > 0) ? (weights.array() != 0.0).count() : data.rows();
  if (n_obs == 0) {
    throw std::runtime_error("cannot fit a tll copula without observations.");
  }
  if (n_obs == 1) {
    // no dependence to estimate, and no correlation to choose a bandwidth from
    interp_grid_ = std::make_shared<InterpolationGrid>(
      grid_points, Eigen::MatrixXd::Ones(grid_size, grid_size));
    npars_ = 1.0;
    set_loglik(0.0);
    return;
  }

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
  const auto order = tools_stats::order_from_ranks(psobs.col(0));
  Eigen::Matrix2d B =
    select_bandwidth(z_data, method, weights, observations, order);
  B *= mult;

  // find latent sample in case observations are discrete
  if (discrete) {
    psobs =
      tools_stats::find_latent_sample(data, std::pow(B(0, 0) * B(1, 1), 0.25));
    z_data = tools_stats::qnorm(psobs);
  }

  // compute the density estimator (first column estimate, second influence)
  Eigen::MatrixXd ll_fit =
    fit_local_likelihood(nodes, z_data, B, method, weights);

  // transform density estimate to copula scale
  const Eigen::VectorXd phi = tools_stats::dnorm(nodes);
  const Eigen::MatrixXd phi_2d = tools_eigen::expand_grid(phi);
  Eigen::VectorXd c = ll_fit.col(0).cwiseQuotient(phi_2d.rowwise().prod());
  // store values in mxm grid
  Eigen::MatrixXd values(grid_size, grid_size);
  values =
    Eigen::Map<Eigen::MatrixXd>(c.data(), grid_size, grid_size).transpose();
  // mixed with independence: a line of the grid without data nearby becomes
  // uniform, and only a positive grid can always be scaled to uniform margins;
  // the estimate has the mean weight as its mass, not one if rows were dropped
  const double mass = (weights.size() > 0) ? weights.mean() : 1.0;
  values.array() += regularization() * mass;

  // create interpolation grid
  interp_grid_ = std::make_shared<InterpolationGrid>(grid_points, values);

  // compute effective degrees of freedom via interpolation ---------
  // stabilize interpolation by restricting to plausible range
  Eigen::VectorXd infl_vec = ll_fit.col(1).cwiseMin(1.3).cwiseMax(-0.2);
  Eigen::MatrixXd infl(grid_size, grid_size);
  infl = Eigen::Map<Eigen::MatrixXd>(infl_vec.data(), grid_size, grid_size)
           .transpose();
  // don't normalize margins of the EDF! (norm_times = 0)
  auto infl_grid = InterpolationGrid(grid_points, infl, 0);
  if (discrete) {
    // for discrete, use mid ranks to compute EDF and log-likelihood
    // (this is closer to "observations" than jittered or "upper" pseudo data);
    // an observation counts once however often it is repeated
    const Eigen::VectorXd ones = Eigen::VectorXd::Ones(data.rows());
    npars_ = infl_grid.interpolate(observations)
               .cwiseQuotient(multiplicity(
                 observations, tools_stats::default_soft_scale(), ones))
               .sum();
    npars_ = std::max(npars_, 1.0);
  } else {
    npars_ = std::max(infl_grid.interpolate(data).sum(), 1.0);
  }
  set_loglik(pdf(data).array().log().sum());
}
}

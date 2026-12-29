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
//! @param order As for `multiplicity()`.
inline Eigen::Matrix2d
TllBicop::select_bandwidth(const Eigen::MatrixXd& x,
                           const std::string& method,
                           const Eigen::VectorXd& weights,
                           const Eigen::MatrixXd& observations,
                           const std::vector<size_t>& order)
{
  double cor = wdm::wdm(x, "cor", weights)(0, 1);
  // undefined if one observation has nearly all the weight
  cor = std::isnan(cor) ? 0.0 : std::min(std::max(cor, -0.95), 0.95);
  Eigen::Matrix2d cov;
  cov << 1.0, cor, cor, 1.0;

  const Eigen::VectorXd w = tools_stats::normalize_weights(x.rows(), weights);
  // the effective sample size: with weights, fewer than there are rows
  const double n = 1.0 / w.squaredNorm();
  const double mult =
    ((method == "constant") ? 1.0 : 1.5) *
    std::pow(n, (method == "quadratic") ? -1.0 / 5.0 : -1.0 / 3.0);
  // rows that repeat each other are one draw, unless both variables are
  // discrete: ties are natural then
  const bool discrete = (var_types_[0] == "d") && (var_types_[1] == "d");
  const double noise =
    discrete ? w.squaredNorm() : w.dot(multiplicity(observations, w, order));
  // the squared bandwidth that minimizes the integrated squared error is
  // proportional to the curvature to the power of -1/3
  const double curvature = tools_stats::relative_curvature(x, cor, w, noise);
  const double scale = 1.15 * std::pow(std::max(1.0, curvature), -1.0 / 3.0);

  return mult * cov * scale;
}

//! the kernel-weighted moments of the differences between observations and
//! nodes.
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
//! @param x Observations.
//! @param root Lower triangular root of the bandwidth matrix.
//! @param order Highest order `p + q` of the moments.
//! @param weights Optional weights for the observations.
inline TllBicop::LocalMoments
TllBicop::local_moments(const Eigen::VectorXd& nodes,
                        const Eigen::MatrixXd& x,
                        const Eigen::Matrix2d& root,
                        int order,
                        const Eigen::VectorXd& weights)
{
  using Eigen::Index;
  const Index m = nodes.size();
  const double step = nodes(1) - nodes(0);
  const Eigen::Matrix2d irB = root.inverse();
  const bool weighted = weights.size() > 0;

  // in bandwidths; the reach from the center of a tile covers all nodes within
  // ten bandwidths of its observations
  const double width = 8.0;
  const double reach = 10.0 + width / std::sqrt(2.0);
  std::map<std::pair<double, double>, std::vector<Index>> tiles;
  for (Index i = 0; i < x.rows(); ++i) {
    const Eigen::Vector2d y = irB * x.row(i).transpose() / width;
    tiles[{ std::floor(y(0)), std::floor(y(1)) }].push_back(i);
  }
  const auto nodes_near = [&](double center, double radius) {
    const double* end = nodes.data() + m;
    const double* lo = std::lower_bound(nodes.data(), end, center - radius);
    const double* hi = std::upper_bound(lo, end, center + radius);
    return std::pair<Index, Index>(lo - nodes.data(), hi - lo);
  };

  // `start * exp(slope * node) * (x - node)^p`, with a block of columns for
  // each `p`; the exponentials by repeated multiplication
  const auto factor = [&](Eigen::ArrayXd& buffer,
                          const Eigen::ArrayXd& start,
                          const Eigen::ArrayXd& slope,
                          const Eigen::ArrayXd& x_j,
                          const Eigen::ArrayXd& node) {
    const Index k = node.size();
    Eigen::Map<Eigen::ArrayXXd> f(buffer.data(), x_j.size(), (order + 1) * k);
    const Eigen::ArrayXd ratio = (step * slope).exp();
    f.col(0) = start * (node(0) * slope).exp();
    for (Index j = 1; j < k; ++j) {
      f.col(j) = f.col(j - 1) * ratio;
    }
    for (Index j = k; j < f.cols(); ++j) {
      f.col(j) = f.col(j - k) * (x_j - node(j % k));
    }
    return f;
  };

  LocalMoments moments;
  moments.kernel.setZero(m, m);
  for (int p = 0; p <= order; ++p) {
    for (int q = 0; q <= order - p; ++q) {
      moments.sums[p][q].setZero(m, m);
    }
  }
  // batches that fit in the cache
  const size_t batch = 512;
  Eigen::ArrayXd buffer1(static_cast<Index>(batch) * m * (order + 1));
  Eigen::ArrayXd buffer2(buffer1.size());
  for (const auto& [tile, members] : tiles) {
    const Eigen::Vector2d center =
      root * width * Eigen::Vector2d(tile.first + 0.5, tile.second + 0.5);
    const auto [a, na] = nodes_near(center(0), reach * root.row(0).norm());
    const auto [b, nb] = nodes_near(center(1), reach * root.row(1).norm());
    if ((na == 0) || (nb == 0)) {
      continue;
    }
    const Eigen::ArrayXd node1 = nodes.segment(a, na).array() - center(0);
    const Eigen::ArrayXd node2 = nodes.segment(b, nb).array() - center(1);
    // `exp(-|e|^2 / 2)`; squared, because the vectorized exponential does not
    // underflow
    Eigen::ArrayXXd at_nodes(na, nb);
    for (Index j = 0; j < nb; ++j) {
      at_nodes.col(j) = irB(1, 0) * node1 + irB(1, 1) * node2(j);
    }
    at_nodes = at_nodes.square().colwise() + (irB(0, 0) * node1).square();
    at_nodes = (-0.25 * at_nodes).exp().square().eval();

    for (size_t from = 0; from < members.size(); from += batch) {
      const auto n = static_cast<Index>(std::min(batch, members.size() - from));
      Eigen::MatrixXd offset(n, 2);
      Eigen::ArrayXd w(weighted ? n : 0);
      for (Index i = 0; i < n; ++i) {
        const Index obs = members[from + static_cast<size_t>(i)];
        offset.row(i) = x.row(obs) - center.transpose();
        if (weighted) {
          w(i) = weights(obs);
        }
      }
      const Eigen::MatrixXd v = offset * irB.transpose();
      const Eigen::MatrixXd slope = v * irB;
      const auto left = factor(
        buffer1, Eigen::ArrayXd::Ones(n), slope.col(0), offset.col(0), node1);
      auto right = factor(buffer2,
                          (-0.5 * v.rowwise().squaredNorm()).array().exp(),
                          slope.col(1),
                          offset.col(1),
                          node2);
      if (weighted) {
        moments.kernel.block(a, b, na, nb).array() +=
          at_nodes *
          (left.leftCols(na).matrix().transpose() * right.leftCols(nb).matrix())
            .array();
        right.colwise() *= w;
      }
      for (int p = 0; p <= order; ++p) {
        const Eigen::MatrixXd products =
          left.middleCols(p * na, na).matrix().transpose() *
          right.leftCols((order - p + 1) * nb).matrix();
        for (int q = 0; q <= order - p; ++q) {
          moments.sums[p][q].block(a, b, na, nb).array() +=
            at_nodes * products.middleCols(q * nb, nb).array();
        }
      }
    }
  }
  if (!weighted) {
    moments.kernel = moments.sums[0][0];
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
//!   spaced.
//! @param x_data Observations.
//! @param B Bandwidth matrix.
//! @param method Order of local polynomial approximation; either `"constant"`,
//!   `"linear"`, or `"quadratic"`.
//! @param weights Vector of weights for the observations
//! @return The estimated density and the influence at every pair of nodes, with
//!   the first coordinate in the rows.
inline std::pair<Eigen::MatrixXd, Eigen::MatrixXd>
TllBicop::fit_local_likelihood(const Eigen::VectorXd& nodes,
                               const Eigen::MatrixXd& x_data,
                               const Eigen::Matrix2d& B,
                               const std::string& method,
                               const Eigen::VectorXd& weights)
{
  const Eigen::Index m = nodes.size();
  const int order = (method == "constant") ? 0 : ((method == "linear") ? 1 : 2);
  const Eigen::Matrix2d root = B.llt().matrixL();
  const Eigen::Matrix2d irB = root.inverse();
  const auto [sums, kernel] =
    local_moments(nodes, x_data, root, order, weights);

  static constexpr double inv_two_pi = 0.15915494309189533577;
  const double scale =
    inv_two_pi * irB.determinant() / static_cast<double>(x_data.rows());
  Eigen::MatrixXd density = Eigen::MatrixXd::Zero(m, m);
  Eigen::MatrixXd influence =
    Eigen::MatrixXd::Constant(m, m, std::numeric_limits<double>::infinity());
  for (Eigen::Index k = 0; k < m * m; ++k) {
    const double weight = sums[0][0](k);
    double factor = 1.0;
    double growth = 1.0;
    if (order > 0) {
      const Eigen::Vector2d mu =
        irB * Eigen::Vector2d(sums[1][0](k), sums[0][1](k)) / weight;
      Eigen::Matrix2d S = Eigen::Matrix2d::Identity();
      if (order == 2) {
        S << sums[2][0](k), sums[1][1](k), sums[1][1](k), sums[0][2](k);
        S = irB * S * irB.transpose() / weight - mu * mu.transpose();
        S.diagonal().array() += regularization();
      }
      const double t = mu.dot(S.inverse() * mu);
      factor = std::exp(-0.5 * t) / std::sqrt(S.determinant());
      growth = (order == 1) ? 1.0 + t : 2.0 + 0.5 * t * t;
    }
    // not finite where next to no observation carries any weight
    if ((weight > 0.0) && (std::isfinite)(factor)) {
      density(k) = scale * weight * factor;
      influence(k) = growth / kernel(k);
    }
  }

  return { density, influence };
}

//! The weight of the points close to each point, counted continuously:
//! \f$ m_i = \sum_j w_j e^{-\|x_i - x_j\|^2 / (2 s^2)} \f$, with \f$ s \f$
//! the `default_soft_scale()`.
//!
//! @param x Points, one per row.
//! @param weights Weights of the points.
//! @param order Optional; the order of the points in the first coordinate,
//!   which saves sorting them if few of them are close.
inline Eigen::VectorXd
TllBicop::multiplicity(const Eigen::MatrixXd& x,
                       const Eigen::VectorXd& weights,
                       const std::vector<size_t>& order)
{
  const double scale = tools_stats::default_soft_scale();
  const double reach = 9.0 * scale;
  const auto kernel = [scale](const auto& a, const auto& b) {
    return std::exp(-0.5 * (a - b).squaredNorm() / (scale * scale));
  };

  Eigen::VectorXd count = weights;
  bool few = !order.empty();
  for (size_t k = 0; few && (k < order.size()); ++k) {
    const size_t i = order[k];
    for (size_t l = k + 1; few && (l < order.size()); ++l) {
      const size_t j = order[l];
      if (x(j, 0) - x(i, 0) > reach) {
        break;
      }
      const double near = kernel(x.row(i), x.row(j));
      count(i) += weights(j) * near;
      count(j) += weights(i) * near;
      few = l < k + 10;
    }
  }
  if (few) {
    return count;
  }

  // points within reach have keys within `sqrt(3)` times the reach, and few
  // others do, also on a grid
  std::vector<std::pair<double, Eigen::Index>> keys;
  for (Eigen::Index i = 0; i < x.rows(); ++i) {
    keys.emplace_back(x(i, 0) + std::sqrt(2.0) * x(i, 1), i);
  }
  std::sort(keys.begin(), keys.end());
  struct Point
  {
    Eigen::RowVector2d x;
    double key, weight, count;
  };
  std::vector<Point> points; // without copies
  std::vector<size_t> index(keys.size());
  for (const auto& [key, i] : keys) {
    if (points.empty() || (x.row(i) != points.back().x)) {
      points.push_back({ x.row(i), key, 0.0, 0.0 });
    }
    points.back().weight += weights(i);
    index[static_cast<size_t>(i)] = points.size() - 1;
  }
  for (auto a = points.begin(); a != points.end(); ++a) {
    a->count += a->weight;
    for (auto b = a + 1;
         (b != points.end()) && (b->key - a->key <= std::sqrt(3.0) * reach);
         ++b) {
      const double near = kernel(a->x, b->x);
      a->count += b->weight * near;
      b->count += a->weight * near;
    }
  }
  for (Eigen::Index i = 0; i < x.rows(); ++i) {
    count(i) = points[index[static_cast<size_t>(i)]].count;
  }
  return count;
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
    // independence; the estimate would peak at the observation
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

  // the observations as recorded; if discrete, at mid ranks, which are closer
  // to them than jittered or "upper" pseudo data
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

  const auto [density, influence] =
    fit_local_likelihood(nodes, z_data, B, method, weights);

  // transform density estimate to copula scale
  const Eigen::VectorXd phi = tools_stats::dnorm(nodes);
  Eigen::MatrixXd values = density.cwiseQuotient(phi * phi.transpose());
  // mixed with independence: a line of the grid without data nearby becomes
  // uniform, and only a positive grid can always be scaled to uniform margins;
  // the estimate has the mean weight as its mass, not one if rows were dropped
  const double mass = (weights.size() > 0) ? weights.mean() : 1.0;
  values.array() += regularization() * mass;

  // create interpolation grid
  interp_grid_ = std::make_shared<InterpolationGrid>(grid_points, values);

  // compute effective degrees of freedom via interpolation ---------
  // stabilize interpolation by restricting to plausible range; don't normalize
  // margins of the EDF! (norm_times = 0)
  auto infl_grid = InterpolationGrid(grid_points, influence.cwiseMin(1.3), 0);
  Eigen::VectorXd edf = infl_grid.interpolate(observations);
  if (discrete) {
    // an observation counts once however often it is repeated
    edf = edf.cwiseQuotient(
      multiplicity(observations, Eigen::VectorXd::Ones(data.rows())));
  }
  npars_ = std::max(edf.sum(), 1.0);
  set_loglik(pdf(data).array().log().sum());
}
}

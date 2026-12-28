// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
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

//! selects the bandwidth matrix for local likelihood estimator (covariance
//! times appropriate factor).
//!
//! @param psobs Pseudo-observations.
//! @param x The same observations on the normal scale.
//! @param method Order of local polynomial approximation; either `"constant"`,
//!   `"linear"`, or `"quadratic"`.
//! @param weights Optional weights for the observations.
inline Eigen::Matrix2d
TllBicop::select_bandwidth(const Eigen::MatrixXd& psobs,
                           const Eigen::MatrixXd& x,
                           const std::string& method,
                           const Eigen::VectorXd& weights)
{
  size_t n = x.rows();
  double cor = wdm::wdm(x, "cor", weights)(0, 1);
  double mcor = tools_stats::pairwise_mcor(psobs, weights);
  if ((std::isnan)(cor)) {
    // a single observation, or all the weight on one
    cor = 0.0;
    mcor = 0.0;
  }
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
  double scale = std::pow(std::fabs(cor / mcor), 0.5 * mcor);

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
  Eigen::MatrixXd res(m * m, 2);
  Eigen::Matrix2d S = Eigen::Matrix2d::Identity();
  for (Eigen::Index k = 0; k < m * m; ++k) {
    if (moments.kernel(k) == 0.0) {
      // no observation within reach: the estimate vanishes, and the influence
      // grows without bound as it does
      res(k, 0) = 0.0;
      res(k, 1) = std::numeric_limits<double>::infinity();
      continue;
    }
    const Eigen::Vector2d mu(moments.mean1(k), moments.mean2(k));
    const double f0 = moments.weight(k) * inv_two_pi * det_irB / n;
    res(k, 0) = f0;
    if (order >= 1) {
      if (order == 2) {
        S << moments.scatter11(k), moments.scatter12(k), moments.scatter12(k),
          moments.scatter22(k);
        S /= moments.weight(k);
      }
      double factor =
        std::exp(-0.5 * double(mu.transpose() * S.inverse() * mu)) /
        std::sqrt(S.determinant());
      if (!(std::isfinite)(factor)) {
        // the local covariance can be singular or not positive definite when
        // the true value is equal or close to zero
        factor = 0.0;
      }
      res(k, 0) *= factor;
    }
    // average weight in neighborhood of evaluation point (essentially a
    // kernel regression estimate)
    const double weight = moments.weight(k) / moments.kernel(k);
    res(k, 1) = calculate_infl(
      static_cast<size_t>(x_data.rows()), f0, mu, S, det_irB, method, weight);
  }
  // negative weights can make the estimate negative
  res.col(0) = res.col(0).cwiseMax(0.0);

  return res;
}

//! calculate influence for data point for density estimate based on
//! quantities pre-computed in `fit_local_likelihood()`.
//!
//! @details The influence is `W(0) / n * (1 + m' C^{-1} m) / f0`, with `W(0)`
//! the kernel at zero and `m` and `C` the mean and covariance of the
//! non-constant terms of the local polynomial under `N(mu, S)`, in the
//! whitened coordinates.
//!
//! The quadratic fit needs a positive definite `S`. Where the observations
//! that carry the kernel weight lie on a line or in a single point, `S` is
//! singular, `C` with it, and the influence is infinite.
inline double
TllBicop::calculate_infl(const size_t& n,
                         const double& f0,
                         const Eigen::Vector2d& mu,
                         const Eigen::Matrix2d& S,
                         const double& det_irB,
                         const std::string& method,
                         const double& weight)
{
  // the Gaussian kernel at zero
  static constexpr double kernel0 = 0.15915494309189533577;

  if (method == "constant") {
    // the 1x1 "matrix inverse" is just the reciprocal
    return kernel0 * det_irB / f0 * weight / static_cast<double>(n);
  }

  double q;
  if (method == "linear") {
    // the terms are v ~ N(mu, I)
    q = mu.squaredNorm();
  } else {
    // a determinant within rounding of zero
    if (!((S(0, 0) > 0.0) && (S(1, 1) > 0.0) &&
          (S.determinant() > 1e-12 * S(0, 0) * S(1, 1)))) {
      return std::numeric_limits<double>::infinity();
    }

    // the terms are (v1, v2, v1^2 / 2, v1 v2, v2^2 / 2) with v ~ N(mu, S);
    // their moments follow from Isserlis' theorem
    const Eigen::Index ij[3][2] = { { 0, 0 }, { 0, 1 }, { 1, 1 } };
    const double coef[3] = { 0.5, 1.0, 0.5 };
    Eigen::Matrix<double, 5, 1> mean;
    Eigen::Matrix<double, 5, 5> cov;
    mean.head(2) = mu;
    cov.topLeftCorner(2, 2) = S;
    for (Eigen::Index a = 0; a < 3; ++a) {
      const Eigen::Index i = ij[a][0], j = ij[a][1];
      mean(2 + a) = coef[a] * (S(i, j) + mu(i) * mu(j));
      for (Eigen::Index r = 0; r < 2; ++r) {
        cov(r, 2 + a) = coef[a] * (S(r, i) * mu(j) + S(r, j) * mu(i));
        cov(2 + a, r) = cov(r, 2 + a);
      }
      for (Eigen::Index c = 0; c < 3; ++c) {
        const Eigen::Index k = ij[c][0], l = ij[c][1];
        cov(2 + a, 2 + c) = coef[a] * coef[c] *
                            (S(i, k) * S(j, l) + S(i, l) * S(j, k) +
                             mu(i) * mu(k) * S(j, l) + mu(i) * mu(l) * S(j, k) +
                             mu(j) * mu(k) * S(i, l) + mu(j) * mu(l) * S(i, k));
      }
    }
    q = mean.dot(cov.ldlt().solve(mean));
  }
  if (!(q >= 0.0)) {
    // `q` is a sum of squares or a quadratic form of a covariance; it only
    // comes out negative, or undefined, where it is too large to resolve
    return std::numeric_limits<double>::infinity();
  }

  return kernel0 * det_irB / f0 * (1.0 + q) * weight / static_cast<double>(n);
}

//! The number of points close to each point, counted continuously:
//! \f$ m_i = \sum_j e^{-\|x_i - x_j\|^2 / (2 s^2)} \f$.
//!
//! @param x Points, one per row.
//! @param scale The distance \f$ s \f$.
//! @return The counts, each at least one.
inline Eigen::VectorXd
TllBicop::multiplicity(const Eigen::MatrixXd& x, double scale)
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
  // the distinct points in that order, and how often each occurs
  std::vector<Eigen::Index> point;
  std::vector<double> copies;
  std::vector<size_t> distinct(static_cast<size_t>(n));
  for (const Eigen::Index i : order) {
    if (point.empty() || (x(i, 0) != x(point.back(), 0)) ||
        (x(i, 1) != x(point.back(), 1))) {
      point.push_back(i);
      copies.push_back(0.0);
    }
    copies.back() += 1.0;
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

  bool discrete = (var_types_[0] == "d") || (var_types_[1] == "d");
  // ties broken at random; on a discrete edge, soft ranks
  Eigen::MatrixXd psobs = tools_stats::pair_soft_pseudo_obs(
    data, weights, discrete ? tools_stats::default_soft_scale() : 0.0);
  Eigen::MatrixXd z_data = tools_stats::qnorm(psobs);

  // find bandwidth matrix
  Eigen::Matrix2d B = select_bandwidth(psobs, z_data, method, weights);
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
    psobs = 0.5 * (data.leftCols(2) + data.rightCols(2)).array();
    npars_ =
      infl_grid.interpolate(psobs)
        .cwiseQuotient(multiplicity(psobs, tools_stats::default_soft_scale()))
        .sum();
    npars_ = std::max(npars_, 1.0);
  } else {
    npars_ = std::max(infl_grid.interpolate(data).sum(), 1.0);
  }
  set_loglik(pdf(data).array().log().sum());
}
}

// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vinecopulib/bicop/family.hpp>
#include <vinecopulib/misc/tools_interpolation.hpp>
#include <vinecopulib/misc/tools_stats.hpp>
#include <wdm/eigen.hpp>

namespace vinecopulib {
inline TllBicop::TllBicop()
{
  family_ = BicopFamily::tll;
}

//! selects the bandwidth matrix for local líkelihood estimator (covariance
//! times appropriate factor).
inline Eigen::Matrix2d
TllBicop::select_bandwidth(const Eigen::MatrixXd& x,
                           const std::string& method,
                           const Eigen::VectorXd& weights)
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
  double mcor = tools_stats::pairwise_mcor(x, weights);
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

//! evaluates the local likelihood density estimate on a grid.
//!
//! @details In the coordinates whitened by the bandwidth, let `f0` be the
//! kernel density estimate and `mu` and `S` the kernel-weighted mean and
//! covariance of the observations around an evaluation point. The estimate is
//! `f0` (constant), `f0 * exp(-mu' mu / 2)` (linear) or
//! `f0 * exp(-mu' S^{-1} mu / 2) / sqrt(det S)` (quadratic); see
//! `docs/tll/tll_and_interpolation.tex`.
//!
//! An observation enters the sums of the grid points within ten bandwidths of
//! it in both whitened coordinates. Beyond that the kernel is below `exp(-50)`
//! of its peak. A grid point that no observation reaches gets an estimate of
//! zero and an infinite influence.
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
  const Eigen::Index n = x_data.rows();
  const int order = (method == "constant") ? 0 : ((method == "linear") ? 1 : 2);
  const bool weighted = weights.size() > 0;

  const double first = nodes(0);
  const double step = (nodes(m - 1) - first) / static_cast<double>(m - 1);
  if (!(step > 0.0) ||
      !((nodes - Eigen::VectorXd::LinSpaced(m, first, nodes(m - 1)))
          .cwiseAbs()
          .maxCoeff() <= 1e-8 * step)) {
    throw std::runtime_error("nodes must be ascending and equally spaced.");
  }

  // pre-calculate inverse root of bandwidth matrix and determinant; the root
  // is lower triangular, so with `t = x_data - node` the whitened difference
  // is `(w11 * t1, w21 * t1 + w22 * t2)`
  const Eigen::Matrix2d irB = chol22(B).inverse();
  const double det_irB = irB.determinant();
  const double w11 = irB(0, 0);
  const double w21 = irB(1, 0);
  const double w22 = irB(1, 1);

  // An observation enters the sums of the nodes within `reach` bandwidths of
  // it in both whitened coordinates. Beyond that the kernel is below
  // `exp(-50)` of its peak.
  const double reach = 10.0;
  const double reach1 = reach / w11;
  const double reach2 = reach / w22;
  const double last = static_cast<double>(m - 1);

  // Along the second coordinate the whitened difference falls by `drop` from
  // one node to the next, so the kernel there is the kernel here times a
  // ratio, which itself shrinks by the factor `decay`. Four nodes on, the
  // kernel is the product of four such ratios times the kernel here, and that
  // product shrinks by `decay^16`: four chains that do not wait on each other.
  const double drop = w22 * step;
  const double decay = std::exp(-drop * drop);
  const double decay6 = std::exp(-6.0 * drop * drop);
  const double decay16 = std::exp(-16.0 * drop * drop);
  Eigen::ArrayXd row_kernel(m);
  Eigen::ArrayXd row_ratio(m);
  double* kernel = row_kernel.data();
  double* ratio = row_ratio.data();
  Eigen::ArrayXd row_off_1(m);
  Eigen::ArrayXd row_off_2(m);
  double* off_1 = row_off_1.data();
  double* off_2 = row_off_2.data();
  // how far the second whitened difference has fallen, node by node
  const Eigen::ArrayXd row_fall =
    drop * Eigen::ArrayXd::LinSpaced(m, 0.0, last);
  const double* fall = row_fall.data();

  // per node, for the kernel `K` (without its normalizing constant), the
  // weight `w` and the whitened difference `d`: the sums of `K` and `w K`,
  // the means `mu` of `d` under the weights `w K`, and the sums of
  // `w K (d - mu)(d - mu)'`
  Eigen::ArrayXXd sums = Eigen::ArrayXXd::Zero(m * m, 7);
  double* s_w = sums.col(1).data();
  double* s_k = weighted ? sums.col(0).data() : s_w;
  double* mu_1 = sums.col(2).data();
  double* mu_2 = sums.col(3).data();
  double* s_11 = sums.col(4).data();
  double* s_12 = sums.col(5).data();
  double* s_22 = sums.col(6).data();

  // the covariance is accumulated around the mean, in a second pass
  const int passes = (order == 2) ? 2 : 1;
  for (int pass = 0; pass < passes; ++pass) {
    for (Eigen::Index i = 0; i < n; ++i) {
      const double x1 = x_data(i, 0);
      const double x2 = x_data(i, 1);
      const double w = weighted ? weights(i) : 1.0;

      const double a_lo =
        std::max(std::ceil((x1 - reach1 - first) / step), 0.0);
      const double a_hi =
        std::min(std::floor((x1 + reach1 - first) / step), last);
      if (!(a_lo <= a_hi)) {
        continue;
      }
      for (auto a = static_cast<Eigen::Index>(a_lo);
           a <= static_cast<Eigen::Index>(a_hi);
           ++a) {
        const double t1 = x1 - nodes(a);
        const double d1 = w11 * t1;
        // the second whitened difference vanishes at `center`
        const double center = x2 + w21 * t1 / w22;
        const double b_lo =
          std::max(std::ceil((center - reach2 - first) / step), 0.0);
        const double b_hi =
          std::min(std::floor((center + reach2 - first) / step), last);
        if (!(b_lo <= b_hi)) {
          continue;
        }
        const auto b_first = static_cast<Eigen::Index>(b_lo);
        const Eigen::Index count =
          static_cast<Eigen::Index>(b_hi) - b_first + 1;

        // the kernel at the nodes of this row within reach
        const double d2 = w21 * t1 + w22 * (x2 - nodes(b_first));
        kernel[0] = std::exp(-0.5 * (d1 * d1 + d2 * d2));
        ratio[0] = std::exp(drop * (d2 - 0.5 * drop));
        const Eigen::Index lead = std::min<Eigen::Index>(count, 4);
        for (Eigen::Index j = 1; j < lead; ++j) {
          kernel[j] = kernel[j - 1] * ratio[j - 1];
          ratio[j] = ratio[j - 1] * decay;
        }
        if (count > 4) {
          for (Eigen::Index j = 0; j < 4; ++j) {
            const double squared = ratio[j] * ratio[j];
            ratio[j] = squared * squared * decay6;
          }
          for (Eigen::Index j = 4; j < count; ++j) {
            kernel[j] = kernel[j - 4] * ratio[j - 4];
            ratio[j] = ratio[j - 4] * decay16;
          }
        }

        const Eigen::Index k0 = a * m + b_first;
        if (pass == 0) {
          for (Eigen::Index j = 0; j < count; ++j) {
            s_w[k0 + j] += w * kernel[j];
          }
          if (weighted) {
            for (Eigen::Index j = 0; j < count; ++j) {
              s_k[k0 + j] += kernel[j];
            }
          }
          if (order >= 1) {
            const double wd1 = w * d1;
            for (Eigen::Index j = 0; j < count; ++j) {
              mu_1[k0 + j] += wd1 * kernel[j];
              mu_2[k0 + j] += w * kernel[j] * (d2 - fall[j]);
            }
          }
        } else {
          for (Eigen::Index j = 0; j < count; ++j) {
            off_1[j] = d1 - mu_1[k0 + j];
            off_2[j] = d2 - fall[j] - mu_2[k0 + j];
          }
          for (Eigen::Index j = 0; j < count; ++j) {
            s_11[k0 + j] += w * kernel[j] * off_1[j] * off_1[j];
          }
          for (Eigen::Index j = 0; j < count; ++j) {
            s_12[k0 + j] += w * kernel[j] * off_1[j] * off_2[j];
          }
          for (Eigen::Index j = 0; j < count; ++j) {
            s_22[k0 + j] += w * kernel[j] * off_2[j] * off_2[j];
          }
        }
      }
    }
    if (pass == 0 && order >= 1) {
      sums.col(2) /= sums.col(1);
      sums.col(3) /= sums.col(1);
    }
  }

  static constexpr double inv_two_pi = 0.15915494309189533577;
  Eigen::MatrixXd res(m * m, 2);
  Eigen::Vector2d mu = Eigen::Vector2d::Zero();
  Eigen::Matrix2d S = Eigen::Matrix2d::Identity();
  for (Eigen::Index k = 0; k < m * m; ++k) {
    if (s_k[k] == 0.0) {
      // no observation within reach: the estimate vanishes, and the influence
      // grows without bound as it does
      res(k, 0) = 0.0;
      res(k, 1) = std::numeric_limits<double>::infinity();
      continue;
    }
    const double f0 = s_w[k] * inv_two_pi * det_irB / static_cast<double>(n);
    res(k, 0) = f0;
    if (order >= 1) {
      mu << mu_1[k], mu_2[k];
      if (order == 2) {
        S << s_11[k], s_12[k], s_12[k], s_22[k];
        S /= s_w[k];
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
    const double weight = weighted ? (s_w[k] / s_k[k]) : 1.0;
    res(k, 1) = calculate_infl(
      static_cast<size_t>(n), f0, mu, S, det_irB, method, weight);
  }

  if (weighted) {
    // estimate can be negative if negative weights are used
    res.col(0) = res.col(0).array().max(0.0);
  }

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
  Eigen::Matrix2d B = select_bandwidth(z_data, method, weights);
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

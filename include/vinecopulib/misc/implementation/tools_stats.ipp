// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <vinecopulib/misc/tools_stats_ghalton.hpp>
#include <vinecopulib/misc/tools_stats_sobol.hpp>
#include <vinecopulib/misc/tools_stl.hpp>
#include <wdm/eigen.hpp>
#include <wdm/random.hpp>
#include <wdm/ranks.hpp>

namespace vinecopulib {

//! Utilities for statistical analysis
namespace tools_stats {

//! @brief Simulates from the multivariate uniform distribution.
//!
//! If `qrng = TRUE`, generalized Halton sequences (see `ghalton()`) are used
//! for \f$ d \leq 300 \f$ and Sobol sequences otherwise (see `sobol()`).
//!
//! @param n Number of observations.
//! @param d Dimension.
//! @param qrng If true, quasi-numbers are generated.
//! @param seeds Seeds of the random number generator; if empty (default),
//!   the random number generator is seeded randomly. Given seeds draw the
//!   same numbers on every platform.
//! @return An \f$ n \times d \f$ matrix of independent
//! \f$ \mathrm{U}[0, 1] \f$ random variables, on a grid of \f$ 2^{-53}
//! \f$.
inline Eigen::MatrixXd
simulate_uniform(const size_t& n,
                 const size_t& d,
                 bool qrng,
                 std::vector<int> seeds)
{
  if (qrng) {
    if (d > 300) {
      return tools_stats::sobol(n, d, seeds);
    } else {
      return tools_stats::ghalton(n, d, seeds);
    }
  }
  if ((n < 1) || (d < 1)) {
    throw std::runtime_error("n and d must be at least 1.");
  }
  // wdm's generator, which seeds randomly given no seeds
  wdm::random::RandomGenerator generator(seeds);
  // filled in column-major order, without a second allocation
  return Eigen::MatrixXd::NullaryExpr(
    n, d, [&]() { return generator.sample_double(); });
}

//! @brief Simulates from independendent normals.
//!
//! @param n Number of observations.
//! @param d Dimension.
//! @param qrng If true, quasi-numbers are generated.
//! @param seeds Seeds of the random number generator; if empty (default),
//!   the random number generator is seeded randomly.
//!//!
//! @return An \f$ n \times d \f$ matrix of independent
//! \f$ \mathrm{N}(0, 1) \f$ random variables.
inline Eigen::MatrixXd
simulate_normal(const size_t& n,
                const size_t& d,
                bool qrng,
                std::vector<int> seeds)
{
  return qnorm(tools_stats::simulate_uniform(n, d, qrng, seeds));
}

// (internal) 1-d worker with pre-converted weights; moves `xvec` into
// `wdm::impl::rank` to avoid a copy.
inline Eigen::VectorXd
pseudo_obs_1d_impl(std::vector<double>&& xvec,
                   const std::string& ties_method,
                   const std::vector<double>& weights,
                   const std::vector<int>& seeds,
                   double scale)
{
  // correction for NaNs (must be counted before the move)
  size_t n = xvec.size();
  for (size_t i = 0; i < xvec.size(); i++) {
    if (std::isnan(xvec[i])) {
      n--;
    }
  }
  auto res =
    wdm::impl::rank(std::move(xvec), weights, ties_method, seeds, scale);
  return Eigen::Map<Eigen::VectorXd>(res.data(), res.size()) /
         (static_cast<double>(n) + 1.0);
}

//! @brief Applies the empirical probability integral transform to a data
//! matrix.
//!
//! Gives pseudo-observations from the copula by applying the empirical
//! distribution function (scaled by \f$ n + 1 \f$) to each margin/column.
//!
//! @param x A matrix of real numbers.
//! @param ties_method Indicates how to treat ties; same as in R, see
//! https://stat.ethz.ch/R-manual/R-devel/library/base/html/rank.html.
//! @param weights Vector of weights for the observations.
//! @param seeds Seeds for the random number generator, used only when
//! `ties_method = "random"`; each column appends its index to them.
//! @param scale Distance below which distinct values rank partly as tied, in
//! the units of `x`; zero (default) ranks by value.
//! @return Pseudo-observations of the copula, i.e. \f$ F_X(x) \f$
//! (column-wise).
inline Eigen::MatrixXd
to_pseudo_obs(Eigen::MatrixXd x,
              const std::string& ties_method,
              const Eigen::VectorXd& weights,
              std::vector<int> seeds,
              double scale)
{
  // convert the weights once instead of once per column
  const auto wvec = wdm::utils::convert_vec(weights);
  const size_t n = x.rows();
  for (int j = 0; j < x.cols(); ++j) {
    std::vector<double> xvec(x.data() + n * j, x.data() + n * (j + 1));
    std::vector<int> column_seeds = seeds;
    if (!seeds.empty()) {
      column_seeds.push_back(j);
    }
    x.col(j) = pseudo_obs_1d_impl(
      std::move(xvec), ties_method, wvec, column_seeds, scale);
  }

  return x;
}

//! @brief Applies the empirical probability integral transform to a data
//! vector.
//!
//! Gives pseudo-observations from the copula by applying the empirical
//! distribution function (scaled by \f$ n + 1 \f$) to each margin/column.
//!
//! @param x A vector of real numbers.
//! @param ties_method Indicates how to treat ties; same as in R, see
//! https://stat.ethz.ch/R-manual/R-devel/library/base/html/rank.html.
//! @param weights Vector of weights for the observations.
//! @param seeds Seeds for the random number generator, used only when
//! `ties_method = "random"`.
//! @param scale As for `to_pseudo_obs()`.
//! @return Pseudo-observations of the copula, i.e. \f$ F_X(x) \f$.
inline Eigen::VectorXd
to_pseudo_obs_1d(Eigen::VectorXd x,
                 const std::string& ties_method,
                 const Eigen::VectorXd& weights,
                 std::vector<int> seeds,
                 double scale)
{
  return pseudo_obs_1d_impl(wdm::utils::convert_vec(x),
                            ties_method,
                            wdm::utils::convert_vec(weights),
                            seeds,
                            scale);
}

//! @brief The `scale` of `to_pseudo_obs()` for copula data: the square root of
//! the machine epsilon.
inline double
default_soft_scale()
{
  return std::sqrt(std::numeric_limits<double>::epsilon());
}

//! @brief Whether a pair is in the order of its own values.
//!
//! At the first row whose two values (or, with four columns, left limits)
//! differ, the smaller comes first.
//!
//! @param u A pair, `[u1, u2]` or `[u1, u2, u1^-, u2^-]`.
//! @return Whether the columns have to be swapped.
inline bool
swaps_pair(const Eigen::MatrixXd& u)
{
  for (Eigen::Index i = 0; i < u.rows(); ++i) {
    if (u(i, 0) != u(i, 1)) {
      return u(i, 1) < u(i, 0);
    }
    if ((u.cols() == 4) && (u(i, 2) != u(i, 3))) {
      return u(i, 3) < u(i, 2);
    }
  }
  return false;
}

//! the order of a sample that holds its own ranks: the index of its smallest
//! value, of the next one, and so on.
//!
//! `(n + 1) * x` rounds to the ranks if `x` holds pseudo-observations. If it
//! rounds to every integer from 1 to `n`, these are the ranks whatever `x` is.
//!
//! @param x The sample.
//! @return The order, or an empty vector if the values do not tell it.
inline Eigen::VectorXi
order_from_ranks(const Eigen::Ref<const Eigen::VectorXd>& x)
{
  Eigen::VectorXi order = Eigen::VectorXi::Constant(x.size(), -1);
  const auto n = static_cast<double>(x.size());
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    const double rank = std::floor((n + 1.0) * x(i) + 0.5);
    if (!(rank >= 1.0) || !(rank <= n) ||
        (order(static_cast<Eigen::Index>(rank) - 1) >= 0)) {
      return Eigen::VectorXi();
    }
    order(static_cast<Eigen::Index>(rank) - 1) = static_cast<int>(i);
  }
  return order;
}

//! @brief Pseudo-observations of a pair, as a kernel pair copula ranks it.
//!
//! `to_pseudo_obs(pair, "random", weights, seeds, scale)` of the first two
//! columns, ranked in the pair's own order (`swaps_pair()`).
//!
//! @param data The pair, `[u1, u2]` or `[u1, u2, u1^-, u2^-]`.
//! @param weights Optional weights, one per observation.
//! @param scale As for `to_pseudo_obs()`.
//! @param seeds Seeds of the tie order.
//! @return An \f$ n \times 2 \f$ matrix of pseudo-observations.
inline Eigen::MatrixXd
pair_soft_pseudo_obs(const Eigen::MatrixXd& data,
                     const Eigen::VectorXd& weights,
                     double scale,
                     const std::vector<int>& seeds)
{
  if ((weights.size() == 0) && (scale == 0.0)) {
    // pseudo-observations need no sorting
    const Eigen::Index n = data.rows();
    const std::array<Eigen::VectorXi, 2> order = {
      order_from_ranks(data.col(0)), order_from_ranks(data.col(1))
    };
    if ((order[0].size() > 0) && (order[1].size() > 0)) {
      Eigen::MatrixXd psobs(n, 2);
      for (size_t j : { 0, 1 }) {
        for (Eigen::Index k = 0; k < n; ++k) {
          psobs(order[j](k), static_cast<Eigen::Index>(j)) =
            static_cast<double>(k + 1) / static_cast<double>(n + 1);
        }
      }
      return psobs;
    }
  }

  const bool swapped = swaps_pair(data);
  Eigen::MatrixXd pair = data.leftCols(2);
  if (swapped) {
    pair.col(0).swap(pair.col(1));
  }
  Eigen::MatrixXd psobs = to_pseudo_obs(pair, "random", weights, seeds, scale);
  if (swapped) {
    psobs.col(0).swap(psobs.col(1));
  }
  return psobs;
}

// Construct a box covering from a matrix of samples.
// @param u A matrix of samples.
// @param K The number of boxes in each dimension.
inline BoxCovering::BoxCovering(const Eigen::MatrixXd& u, uint16_t K)
  : u_(u)
  , K_(K)
{
  boxes_.resize(static_cast<size_t>(K) * K);

  n_ = u.rows();
  for (size_t i = 0; i < n_; i++) {
    boxes_[cell(u(i, 0)) * K_ + cell(u(i, 1))].push_back(i);
  }
}

// The cell along one axis containing a coordinate; the unit interval is
// closed at 1, so a coordinate of exactly 1 belongs to the last cell, and
// coordinates outside [0, 1] are assigned to the nearest boundary cell.
inline size_t
BoxCovering::cell(double x) const
{
  const double clamped = std::min(std::max(x, 0.0), 1.0);
  return std::min(static_cast<size_t>(std::floor(clamped * K_)),
                  static_cast<size_t>(K_ - 1));
}

// One past the last cell along one axis that a coordinate can touch, capped
// at the number of cells.
inline size_t
BoxCovering::cell_end(double x) const
{
  const double clamped = std::min(std::max(x, 0.0), 1.0);
  return static_cast<size_t>(std::ceil(clamped * K_));
}

// Get the indices of the samples in a box defined by lower and upper bounds.
// @param lower Lower bounds of the box.
// @param upper Upper bounds of the box.
inline std::vector<size_t>
BoxCovering::get_box_indices(const Eigen::Vector2d& lower,
                             const Eigen::Vector2d& upper) const
{
  std::vector<size_t> indices;
  get_box_indices(lower, upper, indices);
  return indices;
}

// Buffer-reusing variant: clears `indices` and fills it (the capacity
// persists across calls, avoiding an allocation per call).
inline void
BoxCovering::get_box_indices(const Eigen::Vector2d& lower,
                             const Eigen::Vector2d& upper,
                             std::vector<size_t>& indices) const
{
  indices.clear();
  const size_t l0 = cell(lower(0));
  const size_t l1 = cell(lower(1));
  const size_t u0 = cell_end(upper(0));
  const size_t u1 = cell_end(upper(1));

  for (size_t k = l0; k < u0; k++) {
    for (size_t j = l1; j < u1; j++) {
      const std::vector<size_t>& box = boxes_[k * K_ + j];
      // only a box at the edge can hold samples out of bounds
      if ((k > l0) && (k < u0 - 1) && (j > l1) && (j < u1 - 1)) {
        indices.insert(indices.end(), box.begin(), box.end());
        continue;
      }
      for (const size_t i : box) {
        if ((u_(i, 0) >= lower(0)) && (u_(i, 0) <= upper(0)) &&
            (u_(i, 1) >= lower(1)) && (u_(i, 1) <= upper(1))) {
          indices.push_back(i);
        }
      }
    }
  }
}

// Swap a sample in the box covering.
// @param i Index of the sample to swap.
inline void
BoxCovering::swap_sample(size_t i, const Eigen::Vector2d& new_sample)
{
  std::vector<size_t>& box = boxes_[cell(u_(i, 0)) * K_ + cell(u_(i, 1))];
  *std::find(box.begin(), box.end(), i) = box.back();
  box.pop_back();
  u_.row(i) = new_sample;
  boxes_[cell(new_sample(0)) * K_ + cell(new_sample(1))].push_back(i);
}

// SplitMix64's finalizer, in integer arithmetic so every build draws alike
inline uint64_t
mix64(uint64_t z)
{
  z += 0x9e3779b97f4a7c15ULL;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

//! @brief Recovers a continuous latent sample from a sample of a discrete
//! copula.
//!
//! Treats the discrete sample as an interval-censored density estimation
//! problem: observation \f$ i \f$ is only known to lie in the rectangle
//! \f$ (u_{i1}^-, u_{i1}] \times (u_{i2}^-, u_{i2}] \f$. A latent point is
//! initialized inside that rectangle and then refined by `niter` sweeps: for
//! each observation, one of the observations whose current latent point falls
//! in its own rectangle (widened by \f$ b \f$ on the normal scale) is picked
//! uniformly at random, and the latent point is set to that neighbor's value
//! plus Gaussian noise of scale \f$ b \f$ --- a draw from a Gaussian kernel
//! density estimate restricted to the compatible observations. The refined
//! points are not confined to the original rectangles.
//!
//! The draw is deterministic: every random component is drawn from a
//! fixed-seed generator, so repeated calls on the same input agree bit for
//! bit. It is also independent of argument order: recovering the latent sample
//! of \f$ (u_1, u_2) \f$ and of \f$ (u_2, u_1) \f$ gives the same pair of
//! columns, swapped.
//!
//! @param u An \f$ n \times 4 \f$ matrix \f$ (u_1, u_2, u_1^-, u_2^-) \f$
//! holding each observation's distribution function values and their left
//! limits; any other number of columns throws.
//! @param b The bandwidth of the kernel density estimator.
//! @param niter The number of sweeps.
//!
//! @return An \f$ n \times 2 \f$ matrix of pseudo-observations of the latent
//! sample, i.e. on the copula scale rather than the normal scale the sweeps run
//! on.
inline Eigen::MatrixXd
find_latent_sample(const Eigen::MatrixXd& u, double b, size_t niter)
{
  using namespace tools_stats;
  size_t n = u.rows();
  if (u.cols() != 4) {
    throw std::runtime_error("u must have four columns.");
  }

  // the draws are indexed by column, so the pair is put in its own order
  const bool swapped = swaps_pair(u);
  Eigen::MatrixXd v = u;
  if (swapped) {
    v.col(0).swap(v.col(1));
    v.col(2).swap(v.col(3));
  }

  // Pseudo-random, not quasi-random: a low-discrepancy sequence is a
  // deterministic near-lattice whose coordinates are negatively dependent by
  // construction, which is what makes it integrate well and what makes it
  // unusable as per-observation noise -- it imposes that lattice on the latent
  // points and attenuates their dependence. Fixed seeds keep the draw
  // reproducible.
  auto w = simulate_uniform(n, 2, false, { 5 });
  // exactly the value where there is no atom, so that ties stay exact
  Eigen::MatrixXd uu =
    v.rightCols(2).array() +
    w.array() * (v.leftCols(2).array() - v.rightCols(2).array());

  // about four observations per box, in at most 40 x 40 of them
  const double n_boxes = std::ceil(std::sqrt(static_cast<double>(n)) / 2.0);
  auto covering =
    BoxCovering(uu, static_cast<uint16_t>(std::min(n_boxes, 40.0)));
  std::vector<size_t> indices;

  Eigen::MatrixXd lb = qnorm(v.rightCols(2));
  Eigen::MatrixXd ub = qnorm(v.leftCols(2));
  lb = pnorm(lb.array() - b);
  ub = pnorm(ub.array() + b);

  Eigen::MatrixXd x(n, 2), norm_sim(n, 2);

  for (size_t it = 0; it < niter; it++) {
    // soft, so values within rounding cannot reorder the cloud
    uu =
      to_pseudo_obs(uu, "average", Eigen::VectorXd(), {}, default_soft_scale());
    x = qnorm(uu);
    // the seed vectors hold `int`, which a `size_t` does not narrow to
    // implicitly inside a braced initializer
    const auto seed = static_cast<int>(it);
    norm_sim = simulate_normal(n, 2, false, { seed, 5 }).array() * b;
    const uint64_t sweep = mix64(static_cast<uint64_t>(it) + 55);

    for (size_t i = 0; i < n; i++) {
      covering.get_box_indices(lb.row(i), ub.row(i), indices);
      if (!indices.empty()) {
        // the compatible neighbor with the smallest fixed key: uniform, and
        // unchanged unless that neighbor leaves the compatible set
        const uint64_t target = mix64(sweep ^ mix64(i));
        size_t j = indices[0];
        uint64_t best = mix64(target ^ j);
        for (size_t k = 1; k < indices.size(); ++k) {
          const uint64_t key = mix64(target ^ indices[k]);
          if ((key < best) || ((key == best) && (indices[k] < j))) {
            best = key;
            j = indices[k];
          }
        }
        x.row(i) = x.row(j) + norm_sim.row(i);
        uu.row(i) = pnorm(x.row(i));
        covering.swap_sample(i, uu.row(i));
      }
    }
  }

  Eigen::MatrixXd latent =
    to_pseudo_obs(x, "average", Eigen::VectorXd(), {}, default_soft_scale());
  if (swapped) {
    latent.col(0).swap(latent.col(1));
  }
  return latent;
}

//! @brief Centered moving average over `2 * wl + 1` points.
//!
//! A window reaching past either end sums the points it covers; the first and
//! last `wl` positions then take the value of the nearest position that is
//! `wl` away from its end.
//!
//! @param x The sequence.
//! @param wl Half-width of the window.
//! @param cum Buffer for the running sums.
//! @param out Overwritten by the averages.
inline void
win(const Eigen::VectorXd& x,
    size_t wl,
    Eigen::VectorXd& cum,
    Eigen::VectorXd& out)
{
  const Eigen::Index n = x.size();
  const auto half = static_cast<Eigen::Index>(wl);

  // running sums, each with the rounding error of its additions carried along
  // (Knuth's two-sum): a window sum is the difference of two of them, so each
  // has to be accurate to its own last digit
  cum.resize(n + 1);
  cum(0) = 0.0;
  double sum = 0.0;
  double lost = 0.0;
  for (Eigen::Index i = 0; i < n; ++i) {
    const double xi = x(i);
    const double next = sum + xi;
    const double shift = next - sum;
    lost += (sum - (next - shift)) + (xi - shift);
    sum = next;
    cum(i + 1) = sum + lost;
  }

  out.resize(n);
  const double width = 2.0 * static_cast<double>(wl) + 1.0;
  for (Eigen::Index j = 0; j < n; ++j) {
    const Eigen::Index lower = std::max<Eigen::Index>(j - half, 0);
    const Eigen::Index upper = std::min<Eigen::Index>(j + half + 1, n);
    out(j) = (cum(upper) - cum(lower)) / width;
  }
  if (half < n) {
    out.head(half).setConstant(out(half));
    out.tail(half).setConstant(out(n - half - 1));
  }
}

//! the order of a variable: the index of its smallest value, of the next one,
//! and so on; ties keep the order of their indices.
inline Eigen::VectorXi
get_order_1d(const Eigen::Ref<const Eigen::VectorXd>& x)
{
  Eigen::VectorXi order = order_from_ranks(x);
  if (order.size() == 0) {
    const auto sorted = tools_stl::get_order(wdm::utils::convert_vec(x));
    order.resize(x.size());
    std::copy(sorted.begin(), sorted.end(), order.data());
  }
  return order;
}

//! @brief Alternating conditional expectations of two variables.
//!
//! Transforms each of two variables so that the correlation between the
//! transforms is as large as possible, with conditional expectations estimated
//! by moving averages. Under independence or weak dependence the transforms
//! may not settle within `iter_max` rounds. Both are zero where one of them
//! comes out constant, which happens in samples of about a dozen observations
//! or fewer, and always with fewer than four.
//!
//! @param data Two columns of observations.
//! @param weights Optional weights for the observations.
//! @param wl Half-width of the moving average, in observations; `0` stands
//!   for `ceil(n / 5)`.
//! @param iter_max Largest number of rounds.
//! @return The two transformed variables, one per column, with mean zero and
//!   variance one.
inline Eigen::MatrixXd
ace(const Eigen::MatrixXd& data,
    const Eigen::VectorXd& weights,
    size_t wl,
    size_t iter_max)
{
  const Eigen::Index n = data.rows();
  const bool weighted = weights.size() > 0;
  if (weighted && (weights.size() != n)) {
    throw std::runtime_error("weights should have a length equal to "
                             "the number of rows in data");
  }
  if (n < 2) {
    // no variance to standardize
    return Eigen::MatrixXd::Zero(n, 2);
  }

  // default window size
  const auto n_dbl = static_cast<double>(n);
  if (wl == 0) {
    wl = static_cast<size_t>(std::ceil(n_dbl / 5));
  }

  // The transform of a variable is kept in the order of that variable, in
  // which it is smoothed, along with the weights. `partner` is the position of
  // the same observations in the order of the other variable.
  std::array<Eigen::VectorXi, 2> order;
  std::array<Eigen::VectorXi, 2> partner;
  std::array<Eigen::VectorXd, 2> w;
  std::array<Eigen::VectorXd, 2> phi;
  for (size_t i : { 0, 1 }) {
    order[i] = get_order_1d(data.col(static_cast<Eigen::Index>(i)));
    phi[i] = Eigen::VectorXd::LinSpaced(n, 0.0, n_dbl - 1.0);
    phi[i].array() -= (n_dbl - 1.0) / 2.0 - 1.0;
    phi[i] /= std::sqrt(n_dbl * (n_dbl - 1.0) / 12.0);
    if (weighted) {
      w[i].resize(n);
      for (Eigen::Index j = 0; j < n; ++j) {
        w[i](j) = weights(order[i](j));
      }
      phi[i] = phi[i].cwiseProduct(w[i]);
    }
  }
  Eigen::VectorXi rank(n);
  for (size_t i : { 0, 1 }) {
    for (Eigen::Index j = 0; j < n; ++j) {
      rank(order[1 - i](j)) = static_cast<int>(j);
    }
    partner[i].resize(n);
    for (Eigen::Index j = 0; j < n; ++j) {
      partner[i](j) = rank(order[i](j));
    }
  }

  // The stopping criterion is a mean of `n` squares, which rounding moves by
  // up to `n` times the machine epsilon of its value: a smaller change is none.
  const double epsilon = std::numeric_limits<double>::epsilon();
  const double tol = n_dbl * epsilon;
  // A smoothed value is a difference of two running sums over the window
  // width. With `mass` the sum of the magnitudes smoothed, its rounding error
  // and that of centering the column stay below `n + 4` machine epsilons of
  // `mass / width`. For a standardized transform, whose squares sum to
  // `n - 1`, `mass` is at most `mass_max`.
  const double slack =
    (n_dbl + 4.0) * epsilon / (2.0 * static_cast<double>(wl) + 1.0);
  const double w_squared = weighted ? weights.squaredNorm() : n_dbl;
  const double mass_max = std::sqrt(w_squared * (n_dbl - 1.0));
  double mass = weighted ? phi[0].cwiseProduct(w[0]).cwiseAbs().sum()
                         : phi[0].cwiseAbs().sum();
  Eigen::VectorXd other(n);
  Eigen::VectorXd product;
  Eigen::VectorXd cum;
  double gap = 1.0;
  double change = 1.0;
  for (size_t iter = 0; iter < iter_max && change > tol * gap; ++iter) {
    // the second variable given the first, then the first given the second
    for (size_t to : { 1, 0 }) {
      for (Eigen::Index j = 0; j < n; ++j) {
        other(j) = phi[1 - to](partner[to](j));
      }
      if (weighted) {
        product = other.cwiseProduct(w[to]);
      }
      win(weighted ? product : other, wl, cum, phi[to]);
      phi[to].array() -= phi[to].sum() / n_dbl;
      const double spread = phi[to].squaredNorm();
      const double noise = slack * mass;
      if (spread <= n_dbl * noise * noise) {
        // constant up to rounding: nothing to standardize
        return Eigen::MatrixXd::Zero(n, 2);
      }
      phi[to] /= std::sqrt(spread / (n_dbl - 1));
      mass = mass_max;
    }
    const double previous = gap;
    gap = (other - phi[0]).squaredNorm() / n_dbl;
    change = std::fabs(gap - previous);
  }

  Eigen::MatrixXd out(n, 2);
  for (size_t i : { 0, 1 }) {
    for (Eigen::Index j = 0; j < n; ++j) {
      out(order[i](j), static_cast<Eigen::Index>(i)) = phi[i](j);
    }
  }
  return out;
}

//! @name Dependence measures
//! @{

//! calculates the pairwise maximum correlation coefficient.
//!
//! @details The correlation of the two variables transformed by `ace()`.
//! Symmetric in the two variables, as the measure is by definition. Where the
//! transforms do not settle, under independence or weak dependence, the value
//! is the one after 100 rounds of `ace()`: small, and of either sign. Where
//! `ace()` meets a constant conditional expectation, it is zero.
inline double
pairwise_mcor(const Eigen::MatrixXd& x, const Eigen::VectorXd& weights)
{
  // ACE updates one variable first, so the pair is put in its own order
  Eigen::MatrixXd v = x.leftCols(2);
  if (swaps_pair(v)) {
    v.col(0).swap(v.col(1));
  }
  Eigen::MatrixXd phi = ace(v, weights);
  if ((phi.array() == 0.0).all()) {
    return 0.0;
  }
  return wdm::wdm(phi, "cor", weights)(0, 1);
}

//! @brief calculates the pairwise symmetrized Chatterjee's xi.
//!
//! Chatterjee's xi measures how well one variable is a measurable function of
//! the other and is therefore asymmetric. The symmetrized version is the
//! larger of the two directions, so it detects a functional relationship
//! whichever way it runs.
//!
//! @literature
//! Chatterjee, Sourav. *A New Coefficient of Correlation*. Journal of the
//! American Statistical Association 116(536), 2009-2022, 2021
inline double
pairwise_cxi(const Eigen::MatrixXd& x, const Eigen::VectorXd& weights)
{
  double xi12 = wdm::wdm(x.col(0), x.col(1), "cxi", weights);
  double xi21 = wdm::wdm(x.col(1), x.col(0), "cxi", weights);
  if (std::isnan(xi12) || std::isnan(xi21)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return std::max(xi12, xi21);
}
//! @}

//! @brief Simulates from the multivariate Generalized Halton Sequence.
//!
//! For more information on Generalized Halton Sequence, see
//! Faure, H., Lemieux, C. (2009). Generalized Halton Sequences in 2008:
//! A Comparative Study. ACM-TOMACS 19(4), Article 15.
//!
//! @param n Number of observations.
//! @param d Dimension.
//! @param seeds Seeds to scramble the quasi-random numbers; if empty
//! (default),
//!   the quasi-random number generator is seeded randomly.
//!
//! @return An \f$ n \times d \f$ matrix of quasi-random
//! \f$ \mathrm{U}[0, 1] \f$ variables.
inline Eigen::MatrixXd
ghalton(const size_t& n, const size_t& d, const std::vector<int>& seeds)
{
  if ((n < 1) || (d < 1)) {
    throw std::runtime_error("n and d must be at least 1.");
  }

  Eigen::MatrixXd res(d, n);

  // Coefficients of the shift
  Eigen::MatrixXi shcoeff(d, 32);
  Eigen::VectorXi base = tools_ghalton::primes.block(0, 0, d, 1);
  Eigen::MatrixXd u = Eigen::VectorXd::Zero(d, 1);
  auto U = simulate_uniform(d, 32, false, seeds);
  for (int k = 31; k >= 0; k--) {
    shcoeff.col(k) =
      (base.cast<double>()).cwiseProduct(U.block(0, k, d, 1)).cast<int>();
    u = (u + shcoeff.col(k).cast<double>()).cwiseQuotient(base.cast<double>());
  }
  res.block(0, 0, d, 1) = u;

  Eigen::VectorXi perm = tools_ghalton::permTN2.block(0, 0, d, 1);
  Eigen::MatrixXi coeff(d, 32);
  Eigen::VectorXi tmp(d);
  auto mod = [](const int& u1, const int& u2) { return u1 % u2; };
  for (size_t i = 1; i < n; i++) {

    // Find i in the prime base
    tmp = Eigen::VectorXi::Constant(d, static_cast<int>(i));
    coeff = Eigen::MatrixXi::Zero(d, 32);
    int k = 0;
    while ((tmp.maxCoeff() > 0) && (k < 32)) {
      coeff.col(k) = tmp.binaryExpr(base, mod);
      tmp = tmp.cwiseQuotient(base);
      k++;
    }

    u = Eigen::VectorXd::Zero(d);
    k = 31;
    while (k >= 0) {
      tmp = perm.cwiseProduct(coeff.col(k)) + shcoeff.col(k);
      u = u + tmp.binaryExpr(base, mod).cast<double>();
      u = u.cwiseQuotient(base.cast<double>());
      k--;
    }
    res.block(0, i, d, 1) = u;
  }

  return res.transpose();
}

//! @brief Simulates from the multivariate Sobol sequence.
//!
//! For more information on the Sobol sequence, see S. Joe and F. Y. Kuo
//! (2008), constructing Sobol  sequences with better two-dimensional
//! projections, SIAM J. Sci. Comput. 30, 2635–2654.
//!
//! @param n Number of observations.
//! @param d Dimension.
//! @param seeds Seeds to scramble the quasi-random numbers; if empty
//! (default),
//!   the quasi-random number generator is seeded randomly.
//!
//! @return An \f$ n \times d \f$ matrix of quasi-random
//! \f$ \mathrm{U}[0, 1] \f$ variables.
inline Eigen::MatrixXd
sobol(const size_t& n, const size_t& d, const std::vector<int>& seeds)
{
  if ((n < 1) || (d < 1)) {
    throw std::runtime_error("n and d must be at least 1.");
  }

  // output matrix
  Eigen::MatrixXd output = Eigen::MatrixXd::Zero(n, d);

  // L = max number of bits needed
  size_t L =
    static_cast<size_t>(std::ceil(log(static_cast<double>(n)) / log(2.0)));

  // Vector of scrambling factors
  Eigen::MatrixXd scrambling = simulate_uniform(d, 1, false, seeds);

  // C(i) = index from the right of the first zero bit of i + 1
  Eigen::Matrix<size_t, Eigen::Dynamic, 1> C(n);
  C(0) = 1;
  for (size_t i = 1; i < n; i++) {
    C(i) = 1;
    size_t value = i;
    while (value & 1) {
      value >>= 1;
      C(i)++;
    }
  }

  // Compute the first dimension

  // Compute direction numbers scaled by pow(2,32)
  Eigen::Matrix<size_t, Eigen::Dynamic, 1> V(L);
  for (size_t i = 0; i < L; i++) {
    V(i) = static_cast<size_t>(1) << (32 - (i + 1)); // all m's = 1
  }

  // Evaluate X scaled by pow(2,32)
  Eigen::Matrix<size_t, Eigen::Dynamic, 1> X(n);
  X(0) = static_cast<size_t>(scrambling(0) * 4294967296.0);
  for (size_t i = 1; i < n; i++) {
    X(i) = X(i - 1) ^ V(C(i - 1) - 1);
  }
  output.block(0, 0, n, 1) = X.cast<double>();

  // Compute the remaining dimensions
  for (size_t j = 0; j < d - 1; j++) {

    // Get parameters from static vectors
    size_t a = tools_sobol::a_sobol[j];
    size_t s = tools_sobol::s_sobol[j];

    Eigen::Map<Eigen::Matrix<size_t, Eigen::Dynamic, 1>> m(
      tools_sobol::minit_sobol[j], s);

    // Compute direction numbers scaled by pow(2,32)
    for (size_t i = 0; i < std::min(L, s); i++)
      V(i) = m(i) << (32 - (i + 1));

    if (L > s) {
      for (size_t i = s; i < L; i++) {
        V(i) = V(i - s) ^ (V(i - s) >> s);
        for (size_t k = 0; k < s - 1; k++)
          V(i) ^= (((a >> (s - 2 - k)) & 1) * V(i - k - 1));
      }
    }

    // Evaluate X
    X(0) = static_cast<size_t>(scrambling(j + 1) * 4294967296.0);
    for (size_t i = 1; i < n; i++)
      X(i) = X(i - 1) ^ V(C(i - 1) - 1);
    output.block(0, j + 1, n, 1) = X.cast<double>();
  }

  // Scale output by pow(2,32)
  output /= 4294967296.0;

  return output;
}

//! @brief Computes bivariate t probabilities.
//!
//! Based on the method described by
//! Dunnett, C.W. and M. Sobel, (1954),
//! A bivariate generalization of Student's t-distribution
//! with tables for certain special cases,
//! Biometrika 41, pp. 153-169. Translated from the Fortran routines of
//! Alan Genz (www.math.wsu.edu/faculty/genz/software/fort77/mvtdstpack.f).
//!
//! @param z An \f$ n \times 2 \f$ matrix of evaluation points.
//! @param nu Number of degrees of freedom.
//! @param rho Correlation.
//!
//! @return An \f$ n \times 1 \f$ vector of probabilities.
inline Eigen::VectorXd
pbvt(const Eigen::MatrixXd& z, int nu, double rho)
{
  double snu = sqrt(static_cast<double>(nu));
  double ors = 1 - pow(rho, 2.0);
  // even-nu starting value; depends only on rho, so hoisted out of the
  // per-element lambda
  double bvt0 = atan2(sqrt(ors), -rho) / 6.2831853071795862;

  auto f = [snu, nu, ors, rho, bvt0](double h, double k) {
    double d1, d2, bvt, gmph, gmpk, xnkh, xnhk, btnckh, btnchk, btpdkh, btpdhk;
    int hs, ks;

    double hrk = h - rho * k;
    double krh = k - rho * h;
    if (std::fabs(hrk) + ors > 0.) {
      /* Computing 2nd power */
      d1 = hrk;
      /* Computing 2nd power */
      d2 = hrk;
      /* Computing 2nd power */
      double d3 = k;
      xnhk = d1 * d1 / (d2 * d2 + ors * (nu + d3 * d3));
      /* Computing 2nd power */
      d1 = krh;
      /* Computing 2nd power */
      d2 = krh;
      /* Computing 2nd power */
      d3 = h;
      xnkh = d1 * d1 / (d2 * d2 + ors * (nu + d3 * d3));
    } else {
      xnhk = 0.;
      xnkh = 0.;
    }
    d1 = h - rho * k;
    hs = static_cast<int>(d1 >= 0 ? 1 : -1);
    d1 = k - rho * h;
    ks = static_cast<int>(d1 >= 0 ? 1 : -1);
    if (nu % 2 == 0) {
      bvt = bvt0;
      /* Computing 2nd power */
      d1 = h;
      gmph = h / sqrt((nu + d1 * d1) * 16);
      /* Computing 2nd power */
      d1 = k;
      gmpk = k / sqrt((nu + d1 * d1) * 16);
      btnckh = atan2(sqrt(xnkh), sqrt(1 - xnkh)) * 2 / 3.14159265358979323844;
      btpdkh = sqrt(xnkh * (1 - xnkh)) * 2 / 3.14159265358979323844;
      btnchk = atan2(sqrt(xnhk), sqrt(1 - xnhk)) * 2 / 3.14159265358979323844;
      btpdhk = sqrt(xnhk * (1 - xnhk)) * 2 / 3.14159265358979323844;
      size_t i1 = static_cast<size_t>(nu / 2);
      for (size_t j = 1; j <= i1; ++j) {
        double jj = static_cast<double>(j << 1);
        bvt += gmph * (ks * btnckh + 1);
        bvt += gmpk * (hs * btnchk + 1);
        btnckh += btpdkh;
        btpdkh = jj * btpdkh * (1 - xnkh) / (jj + 1);
        btnchk += btpdhk;
        btpdhk = jj * btpdhk * (1 - xnhk) / (jj + 1);
        /* Computing 2nd power */
        d1 = h;
        gmph = gmph * (jj - 1) / (jj * (d1 * d1 / nu + 1));
        /* Computing 2nd power */
        d1 = k;
        gmpk = gmpk * (jj - 1) / (jj * (d1 * d1 / nu + 1));
      }
    } else {
      /* Computing 2nd power */
      d1 = h;
      /* Computing 2nd power */
      d2 = k;
      double qhrk = sqrt(d1 * d1 + d2 * d2 - rho * 2 * h * k + nu * ors);
      double hkrn = h * k + rho * nu;
      double hkn = h * k - nu;
      double hpk = h + k;
      bvt =
        atan2(-snu * (hkn * qhrk + hpk * hkrn), hkn * hkrn - nu * hpk * qhrk) /
        6.2831853071795862;
      if (bvt < -1e-15) {
        bvt += 1;
      }
      /* Computing 2nd power */
      d1 = h;
      gmph = h / (snu * 6.2831853071795862 * (d1 * d1 / nu + 1));
      /* Computing 2nd power */
      d1 = k;
      gmpk = k / (snu * 6.2831853071795862 * (d1 * d1 / nu + 1));
      btnckh = sqrt(xnkh);
      btpdkh = btnckh;
      btnchk = sqrt(xnhk);
      btpdhk = btnchk;
      size_t i1 = static_cast<size_t>((nu - 1) / 2);
      for (size_t j = 1; j <= i1; ++j) {
        double jj = static_cast<double>(j << 1);
        bvt += gmph * (ks * btnckh + 1);
        bvt += gmpk * (hs * btnchk + 1);
        btpdkh = (jj - 1) * btpdkh * (1 - xnkh) / jj;
        btnckh += btpdkh;
        btpdhk = (jj - 1) * btpdhk * (1 - xnhk) / jj;
        btnchk += btpdhk;
        /* Computing 2nd power */
        d1 = h;
        gmph = jj * gmph / ((jj + 1) * (d1 * d1 / nu + 1));
        /* Computing 2nd power */
        d1 = k;
        gmpk = jj * gmpk / ((jj + 1) * (d1 * d1 / nu + 1));
      }
    }
    return bvt;
  };

  return tools_eigen::binaryExpr_or_nan(z, f);
}

//! @brief Compute bivariate normal probabilities.
//!
//! A function for computing bivariate normal probabilities;
//! developed using Drezner, Z. and Wesolowsky, G. O. (1989),
//! On the Computation of the Bivariate Normal Integral,
//! J. Stat. Comput. Simul.. 35 pp. 101-107.
//! with extensive modifications for double precisions by
//! Alan Genz and Yihong Ge. Translated from the Fortran routines of
//! Alan Genz (www.math.wsu.edu/faculty/genz/software/fort77/mvtdstpack.f).
//!
//! @param z An \f$ n \times 2 \f$ matrix of evaluation points.
//! @param rho Correlation.
//!
//! @return An \f$ n \times 1 \f$ vector of probabilities.
inline Eigen::VectorXd
pbvnorm(const Eigen::MatrixXd& z, double rho)
{

  // normal cdf; direct erfc form of the standard normal cdf (avoids the
  // boost distribution-object dispatch on every evaluation)
  static const double inv_sqrt2 = 0.70710678118654752440;
  auto phi = [](double y) { return 0.5 * std::erfc(-y * inv_sqrt2); };

  // set-up required constants
  size_t lg;
  if (std::fabs(rho) < .3f) {
    lg = 3;
  } else if (std::fabs(rho) < .75f) {
    lg = 6;
  } else {
    lg = 10;
  }
  Eigen::VectorXd w(lg), x(lg);
  if (std::fabs(rho) < .3f) {
    w << 0.1713244923791705, 0.3607615730481384, 0.4679139345726904;
    x << -.9324695142031522, -.6612093864662647, -.238619186083197;
  } else if (std::fabs(rho) < .75f) {
    w << 0.04717533638651177, 0.1069393259953183, 0.1600783285433464,
      0.2031674267230659, 0.2334925365383547, 0.2491470458134029;
    x << -.9815606342467191, -.904117256370475, -.769902674194305,
      -.5873179542866171, -.3678314989981802, -.1252334085114692;
  } else {
    w << 0.01761400713915212, 0.04060142980038694, 0.06267204833410906,
      0.08327674157670475, 0.1019301198172404, 0.1181945319615184,
      0.1316886384491766, 0.1420961093183821, 0.1491729864726037,
      0.1527533871307259;
    x << -.9931285991850949, -.9639719272779138, -.9122344282513259,
      -.8391169718222188, -.7463319064601508, -.636053680726515,
      -.5108670019508271, -.3737060887154196, -.2277858511416451,
      -.07652652113349733;
  }

  // everything that depends only on rho and the quadrature nodes is
  // precomputed here instead of once per evaluation point; fixed-size stack
  // tables and branch-gated setup keep single-point calls (the discrete
  // difference quotients evaluate the cdf row by row) as cheap as the
  // pre-hoisting code
  const double asr = asin(rho);
  std::array<double, 10> sn1{}, sn2{}, dn1{}, dn2{};
  std::array<double, 10> xs1{}, rs1{}, xs2{}, rs2{};
  const double as = (1 - rho) * (rho + 1);
  const double a_full = std::sqrt(as);
  const double a_half = a_full / 2;
  if (std::fabs(rho) < .925f) {
    for (size_t i = 0; i < lg; ++i) {
      double sn = std::sin(asr * (x(i) + 1) / 2);
      sn1[i] = sn;
      dn1[i] = 1 - sn * sn;
      sn = std::sin(asr * (-x(i) + 1) / 2);
      sn2[i] = sn;
      dn2[i] = 1 - sn * sn;
    }
  } else {
    for (size_t i = 0; i < lg; ++i) {
      double d1 = a_half * (x(i) + 1);
      xs1[i] = d1 * d1;
      rs1[i] = std::sqrt(1 - xs1[i]);
      d1 = -x(i) + 1;
      xs2[i] = as * (d1 * d1) / 4;
      rs2[i] = std::sqrt(1 - xs2[i]);
    }
  }

  auto f = [lg,
            rho,
            w,
            phi,
            asr,
            &sn1,
            &sn2,
            &dn1,
            &dn2,
            as,
            a_full,
            a_half,
            &xs1,
            &rs1,
            &xs2,
            &rs2](double h, double k) {
    size_t i1;
    double d1, d2, hk, bvn;
    h = -h;
    k = -k;
    hk = h * k;
    bvn = 0.0;
    if (std::fabs(rho) < .925f) {
      double hs = (h * h + k * k) / 2;
      i1 = lg;
      for (size_t i = 0; i < i1; ++i) {
        bvn += w(i) * std::exp((sn1[i] * hk - hs) / dn1[i]);
        bvn += w(i) * std::exp((sn2[i] * hk - hs) / dn2[i]);
      }
      d1 = -h;
      d2 = -k;
      bvn = bvn * asr / 12.566370614359172 + phi(d1) * phi(d2);
    } else {
      if (rho < 0.) {
        k = -k;
        hk = -hk;
      }
      if (std::fabs(rho) < 1.) {
        /* Computing 2nd power */
        d1 = h - k;
        double bs = d1 * d1;
        double c = (4 - hk) / 8;
        double d = (12 - hk) / 16;
        bvn = a_full * std::exp(-(bs / as + hk) / 2) *
              (1 - c * (bs - as) * (1 - d * bs / 5) / 3 + c * d * as * as / 5);
        if (hk > -160.) {
          double b = std::sqrt(bs);
          d1 = -b / a_full;
          bvn -= std::exp(-hk / 2) * std::sqrt(6.283185307179586) * phi(d1) *
                 b * (1 - c * bs * (1 - d * bs / 5) / 3);
        }
        i1 = lg;
        for (size_t i = 0; i < i1; ++i) {
          bvn += a_half * w(i) *
                 (std::exp(-bs / (xs1[i] * 2) - hk / (rs1[i] + 1)) / rs1[i] -
                  std::exp(-(bs / xs1[i] + hk) / 2) *
                    (c * xs1[i] * (d * xs1[i] + 1) + 1));
          /* Computing 2nd power */
          d1 = rs2[i] + 1;
          bvn += a_half * w(i) * std::exp(-(bs / xs2[i] + hk) / 2) *
                 (std::exp(-hk * xs2[i] / (d1 * d1 * 2)) / rs2[i] -
                  (c * xs2[i] * (d * xs2[i] + 1) + 1));
        }
        bvn = -bvn / 6.283185307179586;
      }
      if (rho > 0.) {
        d1 = -std::max(h, k);
        bvn += phi(d1);
      } else {
        bvn = -bvn;
        if (k > h) {
          if (h < 0.) {
            bvn = bvn + phi(k) - phi(h);
          } else {
            d1 = -h;
            d2 = -k;
            bvn = bvn + phi(d1) - phi(d2);
          }
        }
      }
    }
    return bvn;
  };

  return tools_eigen::binaryExpr_or_nan(z, f);
}

}
}

// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <boost/math/distributions.hpp>
#include <memory>
#include <unsupported/Eigen/SpecialFunctions>
#include <vector>
#include <vinecopulib/misc/tools_eigen.hpp>

namespace vinecopulib {

namespace tools_stats {

//! @brief Density function of the Standard normal distribution.
//!
//! @param x Evaluation points.
//!
//! @return An \f$ n \times d \f$ matrix of evaluated densities.
inline Eigen::MatrixXd
dnorm(const Eigen::MatrixXd& x)
{
  static constexpr double inv_sqrt_2pi = 0.39894228040143270286;
  // The square of exp(-x^2 / 4) underflows to zero with every Eigen release;
  // the vectorized exp(-x^2 / 2) of Eigen 3 stays above 5.5e-309.
  return inv_sqrt_2pi * (-0.25 * x.array().square()).exp().square();
}

//! @brief Distribution function of the Standard normal distribution.
//!
//! @param x Evaluation points.
//!
//! @return An \f$ n \times d \f$ matrix of evaluated probabilities.
inline Eigen::MatrixXd
pnorm(const Eigen::MatrixXd& x)
{
  static const double sqrt2 = std::sqrt(2.0);
  // The CDF is exactly 0 or 1 in double precision beyond |x| = 40, so the
  // clamp is exact; it also keeps infinite arguments away from Eigen's erf,
  // which not every release evaluates there. Comparisons with NaN are false,
  // so NaN passes through unchanged.
  const double bound = 40.0;
  auto z = x.array();
  Eigen::ArrayXXd clamped =
    (z > bound).select(bound, (z < -bound).select(-bound, z));
  return 0.5 * (1.0 + (clamped / sqrt2).erf());
}

//! @brief Quantile function of the Standard normal distribution.
//!
//! @param x Evaluation points.
//!
//! @return An \f$ n \times d \f$ matrix of evaluated quantiles.
inline Eigen::MatrixXd
qnorm(const Eigen::MatrixXd& x)
{
  // Inverse normal CDF. Eigen ships a fully packetized generic_ndtri
  // (internal::pndtri) but leaves packet_traits<double>::HasNdtri == 0, so
  // `x.array().ndtri()` falls back to a scalar rational approximation per
  // element. Drive pndtri over packets ourselves (same Cephes algorithm, so
  // numerically identical to ~2e-15) for a ~3x speedup on the qnorm-bound
  // elliptical evaluation paths. The scalar epilogue reuses .ndtri().
  using Packet = Eigen::internal::packet_traits<double>::type;
  constexpr Eigen::Index ps = Eigen::internal::packet_traits<double>::size;
  Eigen::MatrixXd out(x.rows(), x.cols());
  const Eigen::Index n = x.size();
  const double* src = x.data();
  double* dst = out.data();
  Eigen::Index i = 0;
  for (; i + ps <= n; i += ps) {
    Eigen::internal::pstoreu(dst + i,
                             Eigen::internal::pndtri<Packet>(
                               Eigen::internal::ploadu<Packet>(src + i)));
  }
  const Eigen::Index rem = n - i;
  if (rem > 0) {
    Eigen::Map<Eigen::ArrayXd>(dst + i, rem) =
      Eigen::Map<const Eigen::ArrayXd>(src + i, rem).ndtri();
  }
  return out;
}

//! @brief Density function of the Student t distribution.
//!
//! @param x Evaluation points.
//! @param nu Degrees of freedom parameter.
//!
//! @return An \f$ n \times d \f$ matrix of evaluated densities.
inline Eigen::MatrixXd
dt(const Eigen::MatrixXd& x, double nu)
{
  boost::math::students_t dist(nu);
  auto f = [&dist](double y) { return boost::math::pdf(dist, y); };
  return tools_eigen::unaryExpr_or_nan(x, f);
}

//! @brief Distribution function of the Student t distribution.
//!
//! @param x Evaluation points.
//! @param nu Degrees of freedom parameter.
//!
//! @return An \f$ n \times d \f$ matrix of evaluated probabilities.
inline Eigen::MatrixXd
pt(const Eigen::MatrixXd& x, double nu)
{
  boost::math::students_t dist(nu);
  auto f = [&dist](double y) { return boost::math::cdf(dist, y); };
  return tools_eigen::unaryExpr_or_nan(x, f);
}

//! @brief Quantile function of the Student t distribution.
//!
//! @param x Evaluation points.
//! @param nu Degrees of freedom parameter.
//!
//! @return An \f$ n \times d \f$ matrix of evaluated quantiles.
inline Eigen::MatrixXd
qt(const Eigen::MatrixXd& x, double nu)
{
  boost::math::students_t dist(nu);
  auto f = [&dist](double y) { return boost::math::quantile(dist, y); };
  return tools_eigen::unaryExpr_or_nan(x, f);
}

Eigen::MatrixXd
simulate_uniform(const size_t& n,
                 const size_t& d,
                 bool qrng = false,
                 std::vector<int> seeds = std::vector<int>());

Eigen::MatrixXd
simulate_normal(const size_t& n,
                const size_t& d,
                bool qrng = false,
                std::vector<int> seeds = std::vector<int>());

Eigen::VectorXd
to_pseudo_obs_1d(Eigen::VectorXd x,
                 const std::string& ties_method = "average",
                 const Eigen::VectorXd& weights = Eigen::VectorXd(),
                 std::vector<int> seeds = std::vector<int>(),
                 double scale = 0.0);

Eigen::MatrixXd
to_pseudo_obs(Eigen::MatrixXd x,
              const std::string& ties_method = "average",
              const Eigen::VectorXd& weights = Eigen::VectorXd(),
              std::vector<int> seeds = std::vector<int>(),
              double scale = 0.0);

//! @brief Covers the unit hypercube with boxes and assigns each sample to a
//! box.
//!
//! Used internally for recovering the latent sample of a discrete copula.
class BoxCovering
{
public:
  explicit BoxCovering(const Eigen::MatrixXd& u, uint16_t K = 40);
  std::vector<size_t> get_box_indices(const Eigen::Vector2d& lower,
                                      const Eigen::Vector2d& upper) const;
  void get_box_indices(const Eigen::Vector2d& lower,
                       const Eigen::Vector2d& upper,
                       std::vector<size_t>& indices) const;
  void swap_sample(size_t i, const Eigen::Vector2d& new_sample);

private:
  size_t cell(double x) const;
  size_t cell_end(double x) const;

  Eigen::MatrixXd u_;
  size_t n_;
  uint16_t K_;
  // box (k, j) holds the sample indices in
  // [k/K, (k+1)/K) x [j/K, (j+1)/K), stored flat at position k * K + j
  std::vector<std::vector<size_t>> boxes_;
};

Eigen::MatrixXd
find_latent_sample(const Eigen::MatrixXd& u, double b, size_t niter = 3);

double
default_soft_scale();

bool
swaps_pair(const Eigen::MatrixXd& u);

Eigen::VectorXi
order_from_ranks(const Eigen::Ref<const Eigen::VectorXd>& x);

Eigen::MatrixXd
pair_soft_pseudo_obs(const Eigen::MatrixXd& data,
                     const Eigen::VectorXd& weights = Eigen::VectorXd(),
                     double scale = default_soft_scale(),
                     const std::vector<int>& seeds = { 5 });

Eigen::VectorXd
normalize_weights(Eigen::Index n, const Eigen::VectorXd& weights);

Eigen::MatrixXd
ace(const Eigen::MatrixXd& data,
    const Eigen::VectorXd& weights = Eigen::VectorXd());

double
pairwise_mcor(const Eigen::MatrixXd& x,
              const Eigen::VectorXd& weights = Eigen::VectorXd());

double
pseudo_obs_mcor(const Eigen::MatrixXd& psobs,
                const Eigen::VectorXd& weights = Eigen::VectorXd());

double
pairwise_cxi(const Eigen::MatrixXd& x,
             const Eigen::VectorXd& weights = Eigen::VectorXd());

double
relative_curvature(const Eigen::MatrixXd& x,
                   double cor,
                   const Eigen::VectorXd& weights,
                   double noise);

Eigen::MatrixXd
ghalton(const size_t& n,
        const size_t& d,
        const std::vector<int>& seeds = std::vector<int>());

Eigen::MatrixXd
sobol(const size_t& n,
      const size_t& d,
      const std::vector<int>& seeds = std::vector<int>());

Eigen::VectorXd
pbvt(const Eigen::MatrixXd& z, int nu, double rho);

Eigen::VectorXd
pbvnorm(const Eigen::MatrixXd& z, double rho);
}
}

#include <vinecopulib/misc/implementation/tools_stats.ipp>

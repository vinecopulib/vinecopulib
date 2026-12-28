// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace vinecopulib {

namespace tools_optimization {

inline Optimizer::Optimizer(Controls controls)
  : controls_(controls)
{
}

//! @brief maximizes `objective` over a box.
//!
//! Fixed coordinates are removed. One free coordinate is optimized by Brent's
//! method (see `brent()`), more by projected BFGS (see `bfgs()`).
inline Eigen::VectorXd
Optimizer::optimize(const Eigen::VectorXd& initial_parameters,
                    const Eigen::VectorXd& lower_bounds,
                    const Eigen::VectorXd& upper_bounds,
                    const Objective& objective,
                    const Eigen::MatrixXd& hessian)
{
  check_parameters_size(initial_parameters, lower_bounds, upper_bounds);
  run_calls_ = 0;

  std::vector<Eigen::Index> free;
  for (Eigen::Index k = 0; k < lower_bounds.size(); ++k) {
    if (lower_bounds(k) < upper_bounds(k)) {
      free.push_back(k);
    }
  }
  const auto m = static_cast<Eigen::Index>(free.size());
  Eigen::VectorXd x =
    initial_parameters.cwiseMax(lower_bounds).cwiseMin(upper_bounds);

  // the objective as a function of the free coordinates
  Objective sub = [&](const Eigen::VectorXd& xf, Eigen::VectorXd& gf) {
    Eigen::VectorXd theta = x;
    for (Eigen::Index i = 0; i < m; ++i) {
      theta(free[i]) = xf(i);
    }
    Eigen::VectorXd grad;
    if (gf.size() > 0) {
      grad = Eigen::VectorXd::Zero(theta.size());
      ++gradient_calls_;
    }
    ++objective_calls_;
    ++run_calls_;
    double value;
    try {
      value = objective(theta, grad);
    } catch (const std::exception&) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    for (Eigen::Index i = 0; i < gf.size(); ++i) {
      gf(i) = grad(free[i]);
    }
    return value;
  };

  Eigen::VectorXd xf(m);
  for (Eigen::Index i = 0; i < m; ++i) {
    xf(i) = x(free[i]);
  }
  Eigen::VectorXd lf = xf, uf = xf;
  for (Eigen::Index i = 0; i < m; ++i) {
    lf(i) = lower_bounds(free[i]);
    uf(i) = upper_bounds(free[i]);
  }

  if (m == 0) {
    Eigen::VectorXd no_grad;
    objective_max_ = sub(xf, no_grad);
    status_ =
      std::isfinite(objective_max_) ? Status::converged : Status::nonfinite;
  } else if ((m == 1) && std::isfinite(lf(0)) && std::isfinite(uf(0))) {
    xf(0) = brent(xf(0), lf(0), uf(0), [&](double t) {
      Eigen::VectorXd no_grad;
      return sub(Eigen::VectorXd::Constant(1, t), no_grad);
    });
  } else {
    Eigen::MatrixXd hf;
    if (hessian.rows() == x.size() && hessian.cols() == x.size()) {
      hf.resize(m, m);
      for (Eigen::Index i = 0; i < m; ++i) {
        for (Eigen::Index j = 0; j < m; ++j) {
          hf(i, j) = hessian(free[i], free[j]);
        }
      }
    }
    xf = bfgs(xf, lf, uf, sub, hf);
  }

  for (Eigen::Index i = 0; i < m; ++i) {
    x(free[i]) = xf(i);
  }
  return x;
}

//! @brief Brent's method on `[lower, upper]`, started at `x0`.
//!
//! A bracket `a <= b <= c` with `f(b) >= f(a), f(c)` is found by stepping
//! from `x0` and expanding by the golden ratio towards the bounds; a bound can
//! end the bracket. Brent's parabolic and golden-section steps then start from
//! the three evaluated points. When `b` is a bound and the point a tolerance
//! inside is not better, the bound is the solution. Infeasible points count as
//! worse than any feasible one.
inline double
Optimizer::brent(double x0,
                 double lower,
                 double upper,
                 const std::function<double(double)>& f)
{
  const double inf = std::numeric_limits<double>::infinity();
  const double golden = 0.3819660112501051; // (3 - sqrt(5)) / 2
  const double tol = std::ldexp(1.0, -19);  // relative tolerance
  auto g = [&](double t) { // minimized: -f, +inf where infeasible
    const double v = f(t);
    return std::isfinite(v) ? -v : inf;
  };
  auto tol1 = [&](double t) { return tol * std::fabs(t) + tol / 4; };

  // bracket
  double b = std::min(std::max(x0, lower), upper);
  double fb = g(b);
  const double h = 1e-2 * (upper - lower);
  double a = std::max(lower, b - h), c = std::min(upper, b + h);
  double fa = (a < b) ? g(a) : inf, fc = (c > b) ? g(c) : inf;
  while ((fa < fb || fc < fb) && run_calls_ < controls_.maxeval) {
    if (fa < fc) {
      c = b, fc = fb, b = a, fb = fa;
      a = std::max(lower, b - 1.618 * (c - b));
      fa = (a < b) ? g(a) : inf;
    } else {
      a = b, fa = fb, b = c, fb = fc;
      c = std::min(upper, b + 1.618 * (b - a));
      fc = (c > b) ? g(c) : inf;
    }
  }

  // Brent's iterations (as in boost::math::tools::brent_find_minima), from x
  // the best, w the second best and v the third best point
  double x = b, fx = fb, w = b, fw = fb, v = b, fv = fb;
  if (fa < fc && a < b) {
    w = a, fw = fa, v = (c > b) ? c : b, fv = (c > b) ? fc : fb;
  } else if (c > b) {
    w = c, fw = fc, v = (a < b) ? a : b, fv = (a < b) ? fa : fb;
  }
  if ((a == b || c == b) && std::isfinite(fx)) {
    // the bracket ends at the bound x: done if just inside is not better
    const double y = (a == b) ? x + 2 * tol1(x) : x - 2 * tol1(x);
    if (y > a && y < c && !(g(y) < fx)) {
      c = a = x;
    }
  }
  double delta = c - a, delta2 = c - a;
  while (run_calls_ < controls_.maxeval) {
    const double mid = (a + c) / 2;
    const double t1 = tol1(x), t2 = 2 * t1;
    if (std::fabs(x - mid) <= t2 - (c - a) / 2) {
      break;
    }
    bool parabolic = false;
    if (std::fabs(delta2) > t1 && w != x && v != x && v != w) {
      double r = (x - w) * (fx - fv);
      double q = (x - v) * (fx - fw);
      double p = (x - v) * q - (x - w) * r;
      q = 2 * (q - r);
      if (q > 0) {
        p = -p;
      }
      q = std::fabs(q);
      const double td = delta2;
      if (std::fabs(p) < std::fabs(q * td / 2) && p > q * (a - x) &&
          p < q * (c - x)) {
        delta2 = delta;
        delta = p / q;
        const double u = x + delta;
        if ((u - a) < t2 || (c - u) < t2) {
          delta = (mid - x) < 0 ? -t1 : t1;
        }
        parabolic = true;
      }
    }
    if (!parabolic) {
      delta2 = (x >= mid) ? a - x : c - x;
      delta = golden * delta2;
    }
    const double u = (std::fabs(delta) >= t1) ? x + delta
                     : (delta > 0)            ? x + t1
                                              : x - t1;
    const double fu = g(u);
    if (fu <= fx) {
      (u >= x ? a : c) = x;
      v = w, fv = fw, w = x, fw = fx, x = u, fx = fu;
    } else {
      (u < x ? a : c) = u;
      if (fu <= fw || w == x) {
        v = w, fv = fw, w = u, fw = fu;
      } else if (fu <= fv || v == x || v == w) {
        v = u, fv = fu;
      }
    }
  }

  objective_max_ = -fx;
  if (!std::isfinite(fx)) {
    status_ = Status::nonfinite;
  } else if (run_calls_ >= controls_.maxeval) {
    status_ = Status::max_evaluations;
  } else {
    status_ = Status::converged;
  }
  return x;
}

//! @brief Projected BFGS.
//!
//! Works in coordinates `z` where every finite interval is scaled to `[0, 1]`
//! and minimizes `m(z) = -f(theta(z))`. Each iteration:
//!
//! - stops when the projected gradient `P(z - g) - z` is below `gtol`;
//! - takes coordinates within `eps` of a bound, with the gradient pointing
//!   out of the box, as active: they get a diagonally scaled gradient step that
//!   the projection stops at the bound; the free ones a quasi-Newton step
//!   on the corresponding block of the Hessian approximation `B`;
//! - searches along the projection arc `P(z + alpha d)`, halving `alpha`,
//!   for sufficient decrease relative to the actual step;
//! - takes the best step and restarts `B` where the gradient is unbounded and
//!   no decrease is sufficient;
//! - falls back to a scaled projected-gradient step when the search fails, and
//!   stops as stalled when that fails too;
//! - updates `B` by BFGS when the curvature condition holds.
//!
//! It also stops as stalled when a step improves neither `m` nor the projected
//! gradient, which happens where `m` is flat up to rounding.
//!
//! `B` starts from `hessian` when one is given, and is positive definite;
//! otherwise from a multiple of the identity that makes the first step 10% of
//! the box, rescaled after the first step.
//!
//! Accepted steps never increase `m`, so the last iterate is the best one.
inline Eigen::VectorXd
Optimizer::bfgs(const Eigen::VectorXd& initial_parameters,
                const Eigen::VectorXd& lower_bounds,
                const Eigen::VectorXd& upper_bounds,
                const Objective& objective,
                const Eigen::MatrixXd& hessian)
{
  const Eigen::Index n = initial_parameters.size();
  const double inf = std::numeric_limits<double>::infinity();
  const double c1 = 1e-4;
  const double alpha_min = 1e-12;
  const double eps_max = 1e-2;

  // affine scaling: finite intervals to [0, 1], infinite sides unscaled
  Eigen::VectorXd offset(n), scale(n), zl(n), zu(n);
  for (Eigen::Index k = 0; k < n; ++k) {
    const bool lo = std::isfinite(lower_bounds(k));
    const bool hi = std::isfinite(upper_bounds(k));
    scale(k) = (lo && hi) ? upper_bounds(k) - lower_bounds(k) : 1.0;
    offset(k) = lo ? lower_bounds(k) : (hi ? upper_bounds(k) : 0.0);
    zl(k) = lo ? 0.0 : -inf;
    zu(k) = lo ? (hi ? 1.0 : inf) : (hi ? 0.0 : inf);
  }
  auto theta = [&](const Eigen::VectorXd& z) {
    return Eigen::VectorXd((offset + scale.cwiseProduct(z))
                             .cwiseMax(lower_bounds)
                             .cwiseMin(upper_bounds));
  };
  auto project = [&](const Eigen::VectorXd& z) {
    return Eigen::VectorXd(z.cwiseMax(zl).cwiseMin(zu));
  };

  // m(z) and, if requested, its gradient; false if either is not finite
  auto eval = [&](const Eigen::VectorXd& z,
                  bool need_grad,
                  double& m,
                  Eigen::VectorXd& g) -> bool {
    Eigen::VectorXd grad = need_grad ? Eigen::VectorXd(n) : Eigen::VectorXd();
    m = -objective(theta(z), grad);
    if (!std::isfinite(m)) {
      return false;
    }
    if (need_grad) {
      g = -scale.cwiseProduct(grad);
      return g.allFinite();
    }
    return true;
  };

  Eigen::VectorXd z =
    project((initial_parameters - offset).cwiseQuotient(scale));
  double m;
  Eigen::VectorXd g(n);
  if (!eval(z, true, m, g)) {
    objective_max_ = std::isfinite(m) ? -m : -inf;
    status_ = Status::nonfinite;
    return theta(z);
  }

  auto initial_hessian = [&](const Eigen::VectorXd& grad) {
    double gmax = std::max(grad.cwiseAbs().maxCoeff(), controls_.gtol);
    return Eigen::MatrixXd(Eigen::MatrixXd::Identity(n, n) * (gmax / 0.1));
  };
  Eigen::MatrixXd B = initial_hessian(g);
  bool rescale = true;
  if (hessian.rows() == n) {
    Eigen::MatrixXd B0 = scale.asDiagonal() * hessian * scale.asDiagonal();
    if (B0.allFinite() &&
        Eigen::LLT<Eigen::MatrixXd>(B0).info() == Eigen::Success) {
      B = B0;
      rescale = false;
    }
  }

  // projected Armijo search from z along d; on success, z, m, g and B are
  // updated. Where the gradient is unbounded, as at a cusp on a bound, no
  // decrease is sufficient: the best step is taken once shorter ones no longer
  // improve on it.
  auto line_search = [&](const Eigen::VectorXd& d) -> bool {
    Eigen::VectorXd z_best;
    double m_best = m - 1e-10 * (1.0 + std::fabs(m));
    for (double alpha = 1.0; alpha >= alpha_min; alpha /= 2) {
      if (run_calls_ >= controls_.maxeval) {
        return false;
      }
      Eigen::VectorXd z_new = project(z + alpha * d);
      double gs = g.dot(z_new - z);
      if (!(gs < 0.0)) {
        continue;
      }
      const bool first = (alpha == 1.0);
      double m_new;
      Eigen::VectorXd g_new(n);
      const bool finite = eval(z_new, first, m_new, g_new);
      const bool sufficient = finite && (m_new <= m + c1 * gs);
      if (!sufficient) {
        if (finite && m_new < m_best) {
          z_best = z_new;
          m_best = m_new;
          continue;
        }
        if (z_best.size() == 0) {
          continue;
        }
        z_new = z_best;
      }
      if (!(first && sufficient) && !eval(z_new, true, m_new, g_new)) {
        continue;
      }
      const Eigen::VectorXd s = z_new - z;
      const Eigen::VectorXd y = g_new - g;
      z = z_new;
      m = m_new;
      g = g_new;
      if (!sufficient) {
        B = initial_hessian(g);
        rescale = true;
        return true;
      }
      // BFGS update of B with the step just taken
      const double sy = s.dot(y);
      const bool curvature = sy > 1e-10 * s.norm() * y.norm();
      if (rescale && curvature) {
        const double gamma = y.squaredNorm() / sy;
        if (std::isfinite(gamma) && gamma > 0.0) {
          B = Eigen::MatrixXd::Identity(n, n) * gamma;
        }
        rescale = false;
      }
      const Eigen::VectorXd Bs = B * s;
      const double sBs = s.dot(Bs);
      if (curvature && sBs > 0.0) {
        Eigen::MatrixXd B_new =
          B + (y * y.transpose()) / sy - (Bs * Bs.transpose()) / sBs;
        if (B_new.allFinite()) {
          B = B_new;
        }
      }
      return true;
    }
    return false;
  };

  double m_last = inf, pg_last = inf;
  while (true) {
    const double pg = (project(z - g) - z).cwiseAbs().maxCoeff();
    if (pg <= controls_.gtol) {
      status_ = Status::converged;
      break;
    }
    if (m >= m_last && pg >= pg_last) {
      status_ = Status::stalled;
      break;
    }
    m_last = m;
    pg_last = pg;
    if (run_calls_ >= controls_.maxeval) {
      status_ = Status::max_evaluations;
      break;
    }

    // quasi-Newton direction; nearly active coordinates get a gradient step
    const double eps = std::min(eps_max, pg);
    std::vector<Eigen::Index> free_idx;
    Eigen::VectorXd d(n);
    for (Eigen::Index k = 0; k < n; ++k) {
      const bool active = (z(k) <= zl(k) + eps && g(k) > 0.0) ||
                          (z(k) >= zu(k) - eps && g(k) < 0.0);
      if (active) {
        d(k) = -g(k) / B(k, k);
      } else {
        free_idx.push_back(k);
      }
    }
    bool ok = true;
    if (!free_idx.empty()) {
      const auto nf = static_cast<Eigen::Index>(free_idx.size());
      Eigen::MatrixXd B_ff(nf, nf);
      Eigen::VectorXd g_f(nf);
      for (Eigen::Index i = 0; i < nf; ++i) {
        g_f(i) = g(free_idx[i]);
        for (Eigen::Index j = 0; j < nf; ++j) {
          B_ff(i, j) = B(free_idx[i], free_idx[j]);
        }
      }
      Eigen::LLT<Eigen::MatrixXd> llt(B_ff);
      ok = (llt.info() == Eigen::Success);
      if (ok) {
        Eigen::VectorXd d_f = -llt.solve(g_f);
        for (Eigen::Index i = 0; i < nf; ++i) {
          d(free_idx[i]) = d_f(i);
        }
      }
    }
    ok = ok && d.allFinite() && (g.dot(d) < 0.0) && line_search(d);

    if (!ok) {
      // projected-gradient step from the current iterate, then restart the
      // Hessian approximation
      if (run_calls_ >= controls_.maxeval) {
        status_ = Status::max_evaluations;
        break;
      }
      B = initial_hessian(g);
      rescale = true;
      if (!line_search(-g / B(0, 0))) {
        status_ = (run_calls_ >= controls_.maxeval) ? Status::max_evaluations
                                                    : Status::stalled;
        break;
      }
    }
  }

  objective_max_ = -m;
  return theta(z);
}

//! @brief the number of objective evaluations (cumulative over calls).
inline size_t
Optimizer::get_objective_calls() const
{
  return objective_calls_;
}

//! @brief the number of evaluations that included the gradient (cumulative
//! over calls).
inline size_t
Optimizer::get_gradient_calls() const
{
  return gradient_calls_;
}

//! @brief the objective value at the maximum found by the last call.
inline double
Optimizer::get_objective_max() const
{
  return objective_max_;
}

//! @brief why the last call stopped.
inline Status
Optimizer::get_status() const
{
  return status_;
}

//! @brief checks that the sizes of the parameters and bounds match.
inline void
Optimizer::check_parameters_size(const Eigen::VectorXd& initial_parameters,
                                 const Eigen::VectorXd& lower_bounds,
                                 const Eigen::VectorXd& upper_bounds) const
{
  if (initial_parameters.size() != upper_bounds.size()) {
    throw std::runtime_error(
      "initial parameters and and bounds must have same size.");
  }
  if (lower_bounds.size() != upper_bounds.size()) {
    throw std::runtime_error("lower and upper bounds must have same size.");
  }
  if (lower_bounds.size() < 1) {
    throw std::runtime_error("n_parameters should be larger than 0.");
  }
  if ((lower_bounds.array() > upper_bounds.array()).any()) {
    throw std::runtime_error("lower bounds must not exceed upper bounds.");
  }
}

} // namespace tools_optimization

} // namespace vinecopulib

// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <vinecopulib/misc/tools_optimization.hpp>
#include <vinecopulib/misc/tools_stats.hpp>
#include <vinecopulib/misc/tools_stl.hpp>
#include <wdm/eigen.hpp>

namespace vinecopulib {
inline Eigen::MatrixXd
ParBicop::get_parameters() const
{
  return parameters_;
}

inline Eigen::MatrixXd
ParBicop::get_parameters_lower_bounds() const
{
  return parameters_lower_bounds_;
}

inline Eigen::MatrixXd
ParBicop::get_parameters_upper_bounds() const
{
  return parameters_upper_bounds_;
}

inline void
ParBicop::set_parameters(const Eigen::MatrixXd& parameters)
{
  check_parameters(parameters);
  parameters_ = parameters;
}

inline void
ParBicop::flip()
{
  // Most parametric families can be flipped by changing the rotation.
  // This is done in Bicop::flip() directly. All other families need to
  // override this method.
}

// calculate number of parameters
inline double
ParBicop::get_npars() const
{
  // independence copula has no parameters
  if (family_ == BicopFamily::indep) {
    return 0.0;
  }
  // otherwise, return length of parameter vector
  return static_cast<double>(parameters_.size());
}

inline void
ParBicop::set_npars(const double&)
{
  // does nothing
}

// fit
inline void
ParBicop::fit(const Eigen::MatrixXd& data,
              std::string method,
              double,
              size_t,
              const Eigen::VectorXd& weights)
{
  fit_above(data, method, weights, get_parameters_lower_bounds());
}

inline void
ParBicop::fit_above(const Eigen::MatrixXd& data,
                    const std::string& method,
                    const Eigen::VectorXd& weights,
                    const Eigen::MatrixXd& lower_bounds)
{
  // for independence copula we don't have to do anything
  if (family_ == BicopFamily::indep) {
    set_loglik(0.0);
    return;
  }

  check_fit_method(method);
  double tau = wdm::wdm(data.leftCols(2), "tau", weights)(0, 1);

  // for method itau and one-parameter families we don't need to optimize
  if ((method == "itau") && (get_npars() == 1)) {
    set_parameters(tau_to_parameters(tau));
    set_loglik(loglik(data, weights));
    return;
  }

  Eigen::VectorXd lb = lower_bounds;
  Eigen::VectorXd ub = get_parameters_upper_bounds();
  Eigen::MatrixXd starts = get_start_parameters(winsorize_tau(tau));
  if (method == "itau") {
    // the first parameter is set from Kendall's tau, the second maximizes the
    // profile likelihood; Student's degrees of freedom are searched up to 15
    lb(0) = ub(0) = starts(0, 0);
    if (family_ == BicopFamily::student) {
      ub(1) = 15;
    }
  }

  // the objective is the average log-likelihood, so that the optimizer's
  // tolerance does not depend on the sample size. As in `loglik()`, densities
  // are floored at DBL_MIN; a NaN or overflowing density makes a parameter
  // infeasible.
  const bool continuous = (var_types_ == std::vector<std::string>{ "c", "c" });
  const double w_sum =
    weights.size() > 0 ? weights.sum() : static_cast<double>(data.rows());
  // The log-likelihood at the best parameters evaluated is kept: the optimizer
  // returns them, and it equals `loglik(data, weights)` there.
  auto density = [&](const Eigen::VectorXd& pars) {
    return Eigen::ArrayXd(pdf_untrimmed(data, pars.transpose()));
  };
  double best_loglik = -std::numeric_limits<double>::infinity();
  Eigen::VectorXd best_pars;
  auto average = [&](const Eigen::ArrayXd& c, const Eigen::VectorXd& pars) {
    if (!(c <= DBL_MAX).all()) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double ll = loglik_from_pdf(c.max(DBL_MIN).matrix(), weights);
    if (ll > best_loglik) {
      best_loglik = ll;
      best_pars = pars;
    }
    return ll / w_sum;
  };
  auto value = [&](const Eigen::VectorXd& pars) {
    return average(density(pars), pars);
  };
  tools_optimization::Objective objective = [&](const Eigen::VectorXd& pars,
                                                Eigen::VectorXd& grad) {
    Eigen::ArrayXd c = density(pars);
    double val = average(c, pars);
    if (!std::isfinite(val)) {
      return val;
    }
    for (Eigen::Index k = 0; k < grad.size(); ++k) {
      grad(k) = 0.0;
      if (lb(k) == ub(k)) {
        continue;
      }
      if (continuous) {
        // floored densities do not depend on the parameters
        Eigen::ArrayXd score =
          (c < DBL_MIN)
            .select(0.0,
                    logpdf_deriv_raw(
                      data, pars.transpose(), "par" + std::to_string(k + 1))
                      .array());
        if (weights.size() > 0) {
          score *= weights.array();
        }
        grad(k) = score.sum() / w_sum;
      }
      if (!std::isfinite(grad(k)) || !continuous) {
        grad(k) = fd_partial(value, pars, val, k, lb, ub);
      }
    }
    return val;
  };

  // start from the candidate with the highest likelihood
  Eigen::VectorXd start = starts.col(0).cwiseMax(lb).cwiseMin(ub);
  if (starts.cols() > 1) {
    double best = -std::numeric_limits<double>::infinity();
    for (Eigen::Index j = 0; j < starts.cols(); ++j) {
      Eigen::VectorXd candidate = starts.col(j).cwiseMax(lb).cwiseMin(ub);
      double val = value(candidate);
      if (val > best) {
        best = val;
        start = candidate;
      }
    }
  }

  // the outer product of the scores at the start approximates the Hessian
  Eigen::MatrixXd hessian;
  if (continuous && (lb.array() < ub.array()).count() > 1) {
    Eigen::MatrixXd scores(data.rows(), start.size());
    for (Eigen::Index k = 0; k < start.size(); ++k) {
      scores.col(k) = logpdf_deriv_raw(
        data, start.transpose(), "par" + std::to_string(k + 1));
    }
    Eigen::MatrixXd ws = weights.size() > 0
                           ? Eigen::MatrixXd(weights.asDiagonal() * scores)
                           : scores;
    hessian = scores.transpose() * ws / w_sum;
  }

  tools_optimization::Optimizer optimizer;
  Eigen::VectorXd pars = optimizer.optimize(start, lb, ub, objective, hessian);
  set_parameters(pars);
  const bool at_best = (best_pars.size() == pars.size()) && (pars == best_pars);
  double ll = at_best ? best_loglik : loglik(data, weights);

  // The likelihood can have a higher maximum on an edge where the family
  // reduces to a nested family than the one found from the starting values.
  for (const auto& nested : get_nested_families()) {
    auto sub =
      std::static_pointer_cast<ParBicop>(AbstractBicop::create(nested.first));
    sub->set_var_types(var_types_);
    sub->fit(data, "mle", 0.0, 0, weights);
    Eigen::VectorXd edge = nested.second;
    for (Eigen::Index k = 0; k < edge.size(); ++k) {
      if (std::isnan(edge(k))) {
        edge(k) = sub->get_parameters()(0);
      }
    }
    edge = edge.cwiseMax(lb).cwiseMin(ub);
    const double edge_ll = value(edge) * w_sum;
    if (edge_ll > ll) {
      set_parameters(edge);
      ll = edge_ll;
    }
  }
  set_loglik(ll);
}

inline std::vector<std::pair<BicopFamily, Eigen::VectorXd>>
ParBicop::get_nested_families() const
{
  return {};
}

//! ensures that starting values are sufficiently separated from bounds
//! @param tau Kendall's tau
inline double
ParBicop::winsorize_tau(double tau) const
{
  double sign = 1.0;
  if (tau < 0) {
    sign = -1.0;
  }
  if (std::abs(tau) < 0.01) {
    tau = 0.01 * sign;
  } else if (std::abs(tau) > 0.9) {
    tau = 0.9 * sign;
  }
  return tau;
}

//! Sanity checks
//! @{
inline void
ParBicop::check_parameters(const Eigen::MatrixXd& parameters)
{
  check_parameters_size(parameters);
  check_parameters_lower(parameters);
  check_parameters_upper(parameters);
}

inline void
ParBicop::check_parameters_size(const Eigen::MatrixXd& parameters)
{
  // Validate rows and cols unconditionally: a same-size-but-transposed shape
  // (e.g. 1 x p vs p x 1) would otherwise slip through and reach the
  // coefficient-wise bound comparisons in check_parameters_lower/_upper with
  // mismatched shapes (an out-of-bounds read under NDEBUG).
  if (parameters.rows() != parameters_.rows()) {
    std::stringstream message;
    message << "parameters have has wrong number of rows "
            << "for " << get_family_name() << " copula; "
            << "expected: " << parameters_.rows() << ", "
            << "actual: " << parameters.rows() << std::endl;
    throw std::runtime_error(message.str().c_str());
  }
  if (parameters.cols() != parameters_.cols()) {
    std::stringstream message;
    message << "parameters have wrong number of columns "
            << "for " << get_family_name() << " copula; "
            << "expected: " << parameters_.cols() << ", "
            << "actual: " << parameters.cols() << std::endl;
    throw std::runtime_error(message.str().c_str());
  }
}

inline void
ParBicop::check_parameters_lower(const Eigen::MatrixXd& parameters)
{
  if (parameters_lower_bounds_.size() > 0) {
    std::stringstream message;
    if ((parameters.array() < parameters_lower_bounds_.array()).any()) {
      message << "parameters exceed lower bound "
              << "for " << get_family_name() << " copula; " << std::endl
              << "bound:" << std::endl
              << parameters_lower_bounds_ << std::endl
              << "actual:" << std::endl
              << parameters << std::endl;
      throw std::runtime_error(message.str().c_str());
    }
  }
}

inline void
ParBicop::check_parameters_upper(const Eigen::MatrixXd& parameters)
{
  if (parameters_upper_bounds_.size() > 0) {
    std::stringstream message;
    if ((parameters.array() > parameters_upper_bounds_.array()).any()) {
      message << "parameters exceed upper bound "
              << "for " << get_family_name() << " copula; " << std::endl
              << "bound:" << std::endl
              << parameters_upper_bounds_ << std::endl
              << "actual:" << std::endl
              << parameters << std::endl;
      throw std::runtime_error(message.str().c_str());
    }
  }
}

inline void
ParBicop::check_fit_method(const std::string& method)
{
  if (!tools_stl::is_member(method, { "itau", "mle" })) {
    throw std::runtime_error("Method not implemented.");
  }

  if (method == "itau") {
    if (!tools_stl::is_member(family_, bicop_families::itau)) {
      throw std::runtime_error("itau method is not available for this family.");
    }
  }
}

//! @}

//! @name Finite-difference derivative fallbacks
//!
//! Central differences of the value leaves w.r.t. a single component; the
//! second-order versions difference the (possibly analytic) first-derivative
//! leaves. Steps are clipped to the parameter bounds / the unit interval,
//! with the effective step kept in the denominator.
//! @{

//! differentiates `f` w.r.t. component `comp` (0-based parameter index, `-1`
//! for the first argument, `-2` for the second) by central differences.
inline Eigen::VectorXd
ParBicop::fd_deriv(
  const std::function<Eigen::VectorXd(const Eigen::MatrixXd&,
                                      const Eigen::MatrixXd&)>& f,
  const Eigen::MatrixXd& u,
  const Eigen::MatrixXd& parameters,
  int comp)
{
  if (comp >= 0) {
    Eigen::MatrixXd par_plus = parameters;
    Eigen::MatrixXd par_minus = parameters;
    double lb = parameters_lower_bounds_(comp);
    double ub = parameters_upper_bounds_(comp);
    for (Eigen::Index i = 0; i < parameters.rows(); ++i) {
      double par = parameters(i, comp);
      double eps = 1e-4 * std::max(1.0, std::fabs(par));
      par_plus(i, comp) = std::min(par + eps, ub);
      par_minus(i, comp) = std::max(par - eps, lb);
    }
    Eigen::VectorXd diff = f(u, par_plus) - f(u, par_minus);
    if (parameters.rows() == 1) {
      return diff / (par_plus(0, comp) - par_minus(0, comp));
    }
    Eigen::ArrayXd eps = (par_plus.col(comp) - par_minus.col(comp)).array();
    return (diff.array() / eps).matrix();
  }

  // argument derivative; stay strictly inside the unit interval
  Eigen::Index col = (comp == -1) ? 0 : 1;
  Eigen::MatrixXd u_plus = u;
  Eigen::MatrixXd u_minus = u;
  u_plus.col(col) = (u.col(col).array() + 1e-5).min(1 - 1e-10);
  u_minus.col(col) = (u.col(col).array() - 1e-5).max(1e-10);
  Eigen::ArrayXd eps = u_plus.col(col).array() - u_minus.col(col).array();
  return ((f(u_plus, parameters) - f(u_minus, parameters)).array() / eps)
    .matrix();
}

//! finite difference of `f` in coordinate `k` at `x`, where `f0 = f(x)`:
//! central when both neighbors lie within `[lb, ub]` and `f` is finite there,
//! one-sided when only one does, NaN when neither does.
inline double
ParBicop::fd_partial(const std::function<double(const Eigen::VectorXd&)>& f,
                     const Eigen::VectorXd& x,
                     double f0,
                     Eigen::Index k,
                     const Eigen::VectorXd& lb,
                     const Eigen::VectorXd& ub)
{
  const double eps = 1e-4 * std::max(1.0, std::fabs(x(k)));
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Eigen::VectorXd xp = x, xm = x;
  xp(k) = std::min(x(k) + eps, ub(k));
  xm(k) = std::max(x(k) - eps, lb(k));
  const double fp = (xp(k) > x(k)) ? f(xp) : nan;
  const double fm = (xm(k) < x(k)) ? f(xm) : nan;
  if (std::isfinite(fp) && std::isfinite(fm)) {
    return (fp - fm) / (xp(k) - xm(k));
  }
  if (std::isfinite(fp) && std::isfinite(f0)) {
    return (fp - f0) / (xp(k) - x(k));
  }
  if (std::isfinite(fm) && std::isfinite(f0)) {
    return (f0 - fm) / (x(k) - xm(k));
  }
  return nan;
}

inline Eigen::VectorXd
ParBicop::pdf_deriv_raw(const Eigen::MatrixXd& u,
                        const Eigen::MatrixXd& parameters,
                        const std::string& deriv)
{
  auto comps = tools_deriv::parse_components(deriv);
  auto f = [this](const Eigen::MatrixXd& uu, const Eigen::MatrixXd& pp) {
    return pdf_raw(uu, pp);
  };
  return fd_deriv(f, u, parameters, comps[0]);
}

inline Eigen::VectorXd
ParBicop::pdf_deriv2_raw(const Eigen::MatrixXd& u,
                         const Eigen::MatrixXd& parameters,
                         const std::string& deriv)
{
  // difference the first-derivative leaf w.r.t. the second component; this
  // uses the analytic first derivative when the family provides one
  auto comps = tools_deriv::parse_components(deriv);
  auto first = tools_deriv::comp_to_string(comps[0]);
  auto f = [this, first](const Eigen::MatrixXd& uu, const Eigen::MatrixXd& pp) {
    return pdf_deriv_raw(uu, pp, first);
  };
  return fd_deriv(f, u, parameters, comps[1]);
}

inline Eigen::VectorXd
ParBicop::hfunc1_deriv_raw(const Eigen::MatrixXd& u,
                           const Eigen::MatrixXd& parameters,
                           const std::string& deriv)
{
  auto comps = tools_deriv::parse_components(deriv);
  auto f = [this](const Eigen::MatrixXd& uu, const Eigen::MatrixXd& pp) {
    return hfunc1_raw(uu, pp);
  };
  return fd_deriv(f, u, parameters, comps[0]);
}

inline Eigen::VectorXd
ParBicop::hfunc1_deriv2_raw(const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& parameters,
                            const std::string& deriv)
{
  auto comps = tools_deriv::parse_components(deriv);
  auto first = tools_deriv::comp_to_string(comps[0]);
  auto f = [this, first](const Eigen::MatrixXd& uu, const Eigen::MatrixXd& pp) {
    return hfunc1_deriv_raw(uu, pp, first);
  };
  return fd_deriv(f, u, parameters, comps[1]);
}

inline Eigen::VectorXd
ParBicop::hfunc2_deriv_raw(const Eigen::MatrixXd& u,
                           const Eigen::MatrixXd& parameters,
                           const std::string& deriv)
{
  auto comps = tools_deriv::parse_components(deriv);
  auto f = [this](const Eigen::MatrixXd& uu, const Eigen::MatrixXd& pp) {
    return hfunc2_raw(uu, pp);
  };
  return fd_deriv(f, u, parameters, comps[0]);
}

inline Eigen::VectorXd
ParBicop::hfunc2_deriv2_raw(const Eigen::MatrixXd& u,
                            const Eigen::MatrixXd& parameters,
                            const std::string& deriv)
{
  auto comps = tools_deriv::parse_components(deriv);
  auto first = tools_deriv::comp_to_string(comps[0]);
  auto f = [this, first](const Eigen::MatrixXd& uu, const Eigen::MatrixXd& pp) {
    return hfunc2_deriv_raw(uu, pp, first);
  };
  return fd_deriv(f, u, parameters, comps[1]);
}
//! @}
}

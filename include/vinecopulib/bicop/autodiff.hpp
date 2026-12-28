// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <array>
#include <vinecopulib/bicop/abstract.hpp>
#include <vinecopulib/misc/tools_autodiff.hpp>
#include <vinecopulib/misc/tools_eigen.hpp>

namespace vinecopulib {

//! @brief Density and derivative leaves of a parametric family by automatic
//! differentiation.
//!
//! `Family` provides static function templates on a scalar type `T` (`double`
//! or `tools_autodiff::Jet<N, Order>`), with arguments
//! `(const T& u1, const T& u2, const T* parameters)`, that return `{l, q}`
//! with `exp(l) q` the value of a function and `q > 0` a factor whose
//! logarithm would cancel (`q = 1` if there is none):
//!
//! - `pdf_parts` for the density;
//! - `hfunc1_parts` for the first h-function and, for a family that is not
//!   exchangeable, `hfunc2_parts` for the second (used through `Hfunc2`);
//! - `cdf_parts` for the distribution function (evaluated on `double` only).
//!
//! The parts must be free of cancellation, overflow, and underflow wherever
//! the value is representable. The values follow, and every first and second
//! derivative leaf by differentiating `exp(l) q` (or `l + log(q)` for the log
//! density).
//!
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
template<class Family, class Base>
class AutodiffBicop : public Base
{
protected:
  Eigen::VectorXd pdf_raw(const Eigen::MatrixXd& u,
                          const Eigen::MatrixXd& parameters) override
  {
    return values<Pdf>(u, parameters);
  }

  Eigen::VectorXd hfunc1_raw(const Eigen::MatrixXd& u,
                             const Eigen::MatrixXd& parameters) override
  {
    return values<Hfunc1>(u, parameters).cwiseMin(1.0);
  }

  Eigen::VectorXd cdf(const Eigen::MatrixXd& u,
                      const Eigen::MatrixXd& parameters) override
  {
    return values<Cdf>(u, parameters).cwiseMin(1.0);
  }

  Eigen::VectorXd pdf_deriv_raw(const Eigen::MatrixXd& u,
                                const Eigen::MatrixXd& parameters,
                                const std::string& deriv) override
  {
    return leaf<Pdf>(u, parameters, deriv);
  }

  Eigen::VectorXd pdf_deriv2_raw(const Eigen::MatrixXd& u,
                                 const Eigen::MatrixXd& parameters,
                                 const std::string& deriv) override
  {
    return leaf<Pdf>(u, parameters, deriv);
  }

  Eigen::VectorXd hfunc1_deriv_raw(const Eigen::MatrixXd& u,
                                   const Eigen::MatrixXd& parameters,
                                   const std::string& deriv) override
  {
    return leaf<Hfunc1>(u, parameters, deriv);
  }

  Eigen::VectorXd hfunc1_deriv2_raw(const Eigen::MatrixXd& u,
                                    const Eigen::MatrixXd& parameters,
                                    const std::string& deriv) override
  {
    return leaf<Hfunc1>(u, parameters, deriv);
  }

  Eigen::VectorXd logpdf_deriv_raw(const Eigen::MatrixXd& u,
                                   const Eigen::MatrixXd& parameters,
                                   const std::string& deriv) override
  {
    return leaf<LogPdf>(u, parameters, deriv);
  }

  Eigen::VectorXd logpdf_deriv2_raw(const Eigen::MatrixXd& u,
                                    const Eigen::MatrixXd& parameters,
                                    const std::string& deriv) override
  {
    return leaf<LogPdf>(u, parameters, deriv);
  }

  //! the log density and its parameter derivatives in a single pass
  Eigen::MatrixXd logpdf_and_scores(const Eigen::MatrixXd& u,
                                    const Eigen::MatrixXd& parameters) override
  {
    constexpr int p = Family::num_parameters;
    const Eigen::VectorXd par = parameters.row(0);
    std::array<int, p> at{};
    for (int k = 0; k < p; ++k) {
      at[static_cast<size_t>(k)] = k + 2;
    }
    Eigen::MatrixXd out(u.rows(), p + 1);
    for (Eigen::Index i = 0; i < u.rows(); ++i) {
      const auto l = evaluate<LogPdf, p, 1>(u(i, 0), u(i, 1), par, at);
      out(i, 0) = l.v;
      for (int k = 0; k < p; ++k) {
        out(i, k + 1) = l.g[static_cast<size_t>(k)];
      }
    }
    return out;
  }

  // the number of parameters, redefined by families with more than one
  static constexpr int num_parameters = 1;

  //! the density `exp(l) q`
  struct Pdf
  {
    template<class T>
    static T eval(const T& u1, const T& u2, const T* par)
    {
      auto lq = Family::template pdf_parts<T>(u1, u2, par);
      return tools_autodiff::exp(lq[0]) * lq[1];
    }
  };

  //! the log density `l + log(q)`
  struct LogPdf
  {
    template<class T>
    static T eval(const T& u1, const T& u2, const T* par)
    {
      auto lq = Family::template pdf_parts<T>(u1, u2, par);
      return lq[0] + tools_autodiff::log(lq[1]);
    }
  };

  //! the first h-function
  struct Hfunc1
  {
    template<class T>
    static T eval(const T& u1, const T& u2, const T* par)
    {
      auto lq = Family::template hfunc1_parts<T>(u1, u2, par);
      return tools_autodiff::exp(lq[0]) * lq[1];
    }
  };

  //! the second h-function
  struct Hfunc2
  {
    template<class T>
    static T eval(const T& u1, const T& u2, const T* par)
    {
      auto lq = Family::template hfunc2_parts<T>(u1, u2, par);
      return tools_autodiff::exp(lq[0]) * lq[1];
    }
  };

  //! the distribution function
  struct Cdf
  {
    template<class T>
    static T eval(const T& u1, const T& u2, const T* par)
    {
      auto lq = Family::template cdf_parts<T>(u1, u2, par);
      return tools_autodiff::exp(lq[0]) * lq[1];
    }
  };

  //! `F::eval` at every row
  template<class F>
  static Eigen::VectorXd values(const Eigen::MatrixXd& u,
                                const Eigen::MatrixXd& parameters)
  {
    auto f = [](const double& u1,
                const double& u2,
                const Eigen::Ref<const Eigen::VectorXd>& par) {
      return F::template eval<double>(u1, u2, par.data());
    };
    return tools_eigen::binaryExpr_or_nan(u, parameters, f);
  }

  //! the first or second derivative of `F::eval` for the selector `deriv`
  template<class F>
  static Eigen::VectorXd leaf(const Eigen::MatrixXd& u,
                              const Eigen::MatrixXd& parameters,
                              const std::string& deriv)
  {
    auto comps = tools_deriv::parse_components(deriv);
    // inputs are (u1, u2, par1, par2, ...); components encode u1 as -1, u2 as
    // -2 and the k-th parameter as k - 1
    std::array<int, 2> at{};
    for (size_t k = 0; k < comps.size(); ++k) {
      at[k] = (comps[k] < 0) ? -comps[k] - 1 : comps[k] + 2;
    }
    if (comps.size() == 1) {
      auto f = [&](const double& u1,
                   const double& u2,
                   const Eigen::Ref<const Eigen::VectorXd>& par) {
        return evaluate<F, 1, 1>(u1, u2, par, at).g[0];
      };
      return tools_eigen::binaryExpr_or_nan(u, parameters, f);
    }
    if (at[0] == at[1]) {
      auto f = [&](const double& u1,
                   const double& u2,
                   const Eigen::Ref<const Eigen::VectorXd>& par) {
        return evaluate<F, 1, 2>(u1, u2, par, at).h[0];
      };
      return tools_eigen::binaryExpr_or_nan(u, parameters, f);
    }
    auto f = [&](const double& u1,
                 const double& u2,
                 const Eigen::Ref<const Eigen::VectorXd>& par) {
      return evaluate<F, 2, 3>(u1, u2, par, at).h[0];
    };
    return tools_eigen::binaryExpr_or_nan(u, parameters, f);
  }

  //! `F::eval` on jets seeded at the inputs `at` (one per jet variable)
  template<class F, int N, int Order, size_t M>
  static tools_autodiff::Jet<N, Order> evaluate(
    double u1,
    double u2,
    const Eigen::Ref<const Eigen::VectorXd>& par,
    const std::array<int, M>& at)
  {
    using Jet = tools_autodiff::Jet<N, Order>;
    constexpr int max_inputs = 5;
    std::array<Jet, max_inputs> x;
    x[0] = Jet(u1);
    x[1] = Jet(u2);
    for (Eigen::Index k = 0; k < par.size(); ++k) {
      x[static_cast<size_t>(k) + 2] = Jet(par(k));
    }
    for (int i = 0; i < N; ++i) {
      x[static_cast<size_t>(at[static_cast<size_t>(i)])].g[i] = 1.0;
    }
    return F::template eval<Jet>(x[0], x[1], x.data() + 2);
  }
};
}

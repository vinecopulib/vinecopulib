// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

// The jet operations are tiny and must be inlined for the arithmetic to stay
// in registers; GCC's default heuristics stop short of that.
#if defined(_MSC_VER)
#define VINECOPULIB_JET_INLINE __forceinline
#else
#define VINECOPULIB_JET_INLINE __attribute__((always_inline)) inline
#endif

namespace vinecopulib {

//! @brief Second-order forward-mode automatic differentiation.
//!
//! A `Jet<N, O>` carries a value with its gradient and Hessian with respect to
//! `N` seed variables. Functions written once on a scalar type `T` (`double`
//! or `Jet<N, O>`) with the primitives of this namespace give their value or
//! their first and second derivatives. Each primitive evaluates itself and its
//! first two derivatives without cancellation, so a formula that is stable in
//! value has stable derivatives too.
namespace tools_autodiff {

//! A value with its gradient with respect to `N` seed variables and, for
//! `Order == 2`, its Hessian (the upper triangle, row by row) or, for
//! `Order == 3` and `N == 2`, only the mixed second derivative.
template<int N, int Order = 2>
struct Jet
{
  static constexpr int hsize =
    (Order == 2) ? N * (N + 1) / 2 : ((Order == 3) ? 1 : 0);

  //! row and column of the `k`-th Hessian entry
  static constexpr int row(int k)
  {
    if (Order == 3) {
      return 0;
    }
    int i = 0;
    while (k >= N - i) {
      k -= N - i;
      ++i;
    }
    return i;
  }
  static constexpr int col(int k)
  {
    if (Order == 3) {
      return 1;
    }
    return k + row(k) - row(k) * N + row(k) * (row(k) - 1) / 2;
  }

  double v;
  std::array<double, N> g;
  std::array<double, hsize> h;

  Jet(double value = 0.0)
    : v(value)
  {
    g.fill(0.0);
    h.fill(0.0);
  }

  //! the `i`-th seed variable, with value `value`
  static Jet variable(double value, int i)
  {
    Jet x(value);
    x.g[i] = 1.0;
    return x;
  }
};

//! applies a function with value `f` and derivatives `f1`, `f2` at `x.v`
template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
apply(const Jet<N, O>& x, double f, double f1, double f2)
{
  using J = Jet<N, O>;
  J r(f);
  for (int i = 0; i < N; ++i) {
    r.g[i] = f1 * x.g[i];
  }
  for (int k = 0; k < J::hsize; ++k) {
    r.h[k] = f1 * x.h[k] + f2 * x.g[J::row(k)] * x.g[J::col(k)];
  }
  return r;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator+(Jet<N, O> x, const Jet<N, O>& y)
{
  x.v += y.v;
  for (int i = 0; i < N; ++i) {
    x.g[i] += y.g[i];
  }
  for (int k = 0; k < Jet<N, O>::hsize; ++k) {
    x.h[k] += y.h[k];
  }
  return x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator-(Jet<N, O> x)
{
  x.v = -x.v;
  for (auto& gi : x.g) {
    gi = -gi;
  }
  for (auto& hi : x.h) {
    hi = -hi;
  }
  return x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator-(const Jet<N, O>& x, const Jet<N, O>& y)
{
  return x + (-y);
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator*(const Jet<N, O>& x, const Jet<N, O>& y)
{
  using J = Jet<N, O>;
  J r(x.v * y.v);
  for (int i = 0; i < N; ++i) {
    r.g[i] = x.g[i] * y.v + x.v * y.g[i];
  }
  for (int k = 0; k < J::hsize; ++k) {
    const int i = J::row(k), j = J::col(k);
    r.h[k] = x.h[k] * y.v + x.g[i] * y.g[j] + x.g[j] * y.g[i] + x.v * y.h[k];
  }
  return r;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator+(Jet<N, O> x, double c)
{
  x.v += c;
  return x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator+(double c, Jet<N, O> x)
{
  x.v += c;
  return x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator-(Jet<N, O> x, double c)
{
  x.v -= c;
  return x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator-(double c, const Jet<N, O>& x)
{
  return c + (-x);
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator*(Jet<N, O> x, double c)
{
  x.v *= c;
  for (auto& gi : x.g) {
    gi *= c;
  }
  for (auto& hi : x.h) {
    hi *= c;
  }
  return x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator*(double c, const Jet<N, O>& x)
{
  return x * c;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator/(const Jet<N, O>& x, double c)
{
  return x * (1.0 / c);
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
recip(const Jet<N, O>& x)
{
  // the Hessian 2 x'x'/x^3 is formed from x'/x, which does not overflow
  using J = Jet<N, O>;
  const double r = 1.0 / x.v;
  J y(r);
  std::array<double, N> gr{};
  for (int i = 0; i < N; ++i) {
    gr[i] = x.g[i] * r;
    y.g[i] = -gr[i] * r;
  }
  for (int k = 0; k < J::hsize; ++k) {
    y.h[k] = (2.0 * gr[J::row(k)] * gr[J::col(k)] - x.h[k] * r) * r;
  }
  return y;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator/(const Jet<N, O>& x, const Jet<N, O>& y)
{
  return x * recip(y);
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
operator/(double c, const Jet<N, O>& x)
{
  return c * recip(x);
}

//! the value of a scalar, for branching between regimes
inline double
value(double x)
{
  return x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE double
value(const Jet<N, O>& x)
{
  return x.v;
}

inline double
exp(double x)
{
  return std::exp(x);
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
exp(const Jet<N, O>& x)
{
  double e = std::exp(x.v);
  return apply(x, e, e, e);
}

inline double
log(double x)
{
  return std::log(x);
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
log(const Jet<N, O>& x)
{
  // the Hessian x''/x - x'x'/x^2 is formed from x'/x, which does not overflow
  using J = Jet<N, O>;
  const double r = 1.0 / x.v;
  J y(std::log(x.v));
  for (int i = 0; i < N; ++i) {
    y.g[i] = x.g[i] * r;
  }
  for (int k = 0; k < J::hsize; ++k) {
    y.h[k] = x.h[k] * r - y.g[J::row(k)] * y.g[J::col(k)];
  }
  return y;
}

namespace detail {
//! log1p(x); away from 0, log(1 + x) is as accurate and several times faster
inline double
fast_log1p(double x)
{
  return (std::fabs(x) < 0.25) ? std::log1p(x) : std::log(1.0 + x);
}

//! expm1(x); away from 0, exp(x) - 1 is as accurate and several times faster
inline double
fast_expm1(double x)
{
  return (std::fabs(x) < 0.5) ? std::expm1(x) : std::exp(x) - 1.0;
}
}

inline double
log1p(double x)
{
  return detail::fast_log1p(x);
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
log1p(const Jet<N, O>& x)
{
  double r = 1.0 / (1.0 + x.v);
  return apply(x, detail::fast_log1p(x.v), r, -r * r);
}

inline double
expm1(double x)
{
  return detail::fast_expm1(x);
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
expm1(const Jet<N, O>& x)
{
  double e = std::exp(x.v);
  return apply(x, (std::fabs(x.v) < 0.5) ? std::expm1(x.v) : e - 1.0, e, e);
}

namespace detail {
//! value and first two derivatives of sum_k c_k x^k
template<std::size_t K>
std::array<double, 3>
series(const std::array<double, K>& c, double x)
{
  double f = 0.0, f1 = 0.0, f2 = 0.0;
  for (std::size_t k = K; k-- > 0;) {
    f2 = f2 * x + 2.0 * f1;
    f1 = f1 * x + f;
    f = f * x + c[k];
  }
  return { f, f1, f2 };
}

//! value and first two derivatives of (e^x - 1) / x
inline std::array<double, 3>
exprel(double x)
{
  if (std::fabs(x) < 0.5) {
    static const std::array<double, 18> c = [] {
      std::array<double, 18> a{};
      double fact = 1.0;
      for (std::size_t k = 0; k < a.size(); ++k) {
        fact *= static_cast<double>(k + 1);
        a[k] = 1.0 / fact;
      }
      return a;
    }();
    return series(c, x);
  }
  double e = std::exp(x), em = e - 1.0;
  return { em / x,
           (x * e - em) / (x * x),
           ((x * x - 2.0 * x) * e + 2.0 * em) / (x * x * x) };
}

//! value and first two derivatives of log1p(x) / x
inline std::array<double, 3>
log1prel(double x)
{
  if (std::fabs(x) < 0.1) {
    static const std::array<double, 18> c = [] {
      std::array<double, 18> a{};
      for (std::size_t k = 0; k < a.size(); ++k) {
        a[k] = ((k % 2 == 0) ? 1.0 : -1.0) / static_cast<double>(k + 1);
      }
      return a;
    }();
    return series(c, x);
  }
  double l = std::log(1.0 + x), r = 1.0 / (1.0 + x);
  return { l / x,
           (x * r - l) / (x * x),
           (2.0 * l - x * (2.0 + 3.0 * x) * r * r) / (x * x * x) };
}
}

//! (e^x - 1) / x, smooth through x = 0
inline double
exprel(double x)
{
  if (x == 0.0) {
    return 1.0;
  }
  return ((std::fabs(x) < 0.5) ? std::expm1(x) : std::exp(x) - 1.0) / x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
exprel(const Jet<N, O>& x)
{
  auto f = detail::exprel(x.v);
  return apply(x, f[0], f[1], f[2]);
}

//! log1p(x) / x, smooth through x = 0
inline double
log1prel(double x)
{
  if (x == 0.0) {
    return 1.0;
  }
  return ((std::fabs(x) < 0.1) ? std::log1p(x) : std::log(1.0 + x)) / x;
}

template<int N, int O>
VINECOPULIB_JET_INLINE Jet<N, O>
log1prel(const Jet<N, O>& x)
{
  auto f = detail::log1prel(x.v);
  return apply(x, f[0], f[1], f[2]);
}

//! log(e^x + e^y), scaled by the larger argument
template<class T>
T
lse(const T& x, const T& y)
{
  return (value(x) < value(y)) ? y + log1p(exp(x - y)) : x + log1p(exp(y - x));
}

//! log(1 - e^x) for x < 0
template<class T>
T
log1mexp(const T& x)
{
  return (value(x) > -0.6931471805599453) ? log(-expm1(x)) : log1p(-exp(x));
}

//! `{l, q}` with `x + e^y = e^l q` and `q` in [1, 2], for `x >= 0`: the
//! logarithm of the larger term and the sum relative to it
template<class T>
std::array<T, 2>
add_exp(const T& x, const T& y)
{
  if (value(x) <= std::exp(value(y))) {
    return { y, 1.0 + x * exp(-y) };
  }
  T lx = log(x);
  return { lx, 1.0 + exp(y - lx) };
}

//! log(x + e^y) for x >= 0
template<class T>
T
log_add(const T& x, const T& y)
{
  auto lq = add_exp(x, y);
  return lq[0] + log(lq[1]);
}

namespace detail {
//! `{e^z, e^z - 1}`, both to full relative accuracy
inline std::array<double, 2>
exp_expm1(double z)
{
  if (z > -0.6931471805599453) {
    double em = std::expm1(z);
    return { 1.0 + em, em };
  }
  double p = std::exp(z);
  return { p, p - 1.0 };
}

//! `d x`, but 0 where `x` is 0 even if `d` is infinite
inline double
times(double d, double x)
{
  return (x == 0.0) ? 0.0 : d * x;
}
}

//! `{r^e, r^e - 1}`, both to full relative accuracy, for `r` the product of
//! the positive factors `num` divided by the product of the positive factors
//! `den`, and an exponent `e`.
//!
//! The derivatives are assembled from those of each factor, so a factor `f`
//! contributes its second derivative `e (e - 1) (f' / f)^2` (in `num`) or
//! `e (e + 1) (f' / f)^2` (in `den`) with that exact coefficient, and factors
//! of different variables give exactly zero mixed derivatives of `log r`.
template<std::size_t K, std::size_t M>
std::array<double, 2>
pow_ratio(const std::array<double, K>& num,
          const std::array<double, M>& den,
          double e)
{
  double pn = 1.0, pd = 1.0;
  for (double f : num) {
    pn *= f;
  }
  for (double f : den) {
    pd *= f;
  }
  return detail::exp_expm1(e * std::log(pn / pd));
}

template<int N, int O, std::size_t K, std::size_t M>
std::array<Jet<N, O>, 2>
pow_ratio(const std::array<Jet<N, O>, K>& num,
          const std::array<Jet<N, O>, M>& den,
          const Jet<N, O>& e)
{
  using J = Jet<N, O>;
  constexpr std::size_t F = K + M;
  std::array<const J*, F> f{};
  std::array<double, F> sign{};
  double pn = 1.0, pd = 1.0;
  for (std::size_t k = 0; k < K; ++k) {
    f[k] = &num[k];
    sign[k] = 1.0;
    pn *= num[k].v;
  }
  for (std::size_t k = 0; k < M; ++k) {
    f[K + k] = &den[k];
    sign[K + k] = -1.0;
    pd *= den[k].v;
  }
  const double lr = std::log(pn / pd), z = e.v * lr;
  const auto pm = detail::exp_expm1(z);

  // gam[k] = f_k' / f_k and dl = (log r)'
  std::array<std::array<double, N>, F> gam{};
  std::array<double, N> dl{};
  for (std::size_t k = 0; k < F; ++k) {
    for (int i = 0; i < N; ++i) {
      gam[k][i] = f[k]->g[i] / f[k]->v;
      dl[i] += sign[k] * gam[k][i];
    }
  }
  J p(pm[0]);
  for (int i = 0; i < N; ++i) {
    p.g[i] = pm[0] * (e.v * dl[i] + lr * e.g[i]);
  }
  for (int m = 0; m < J::hsize; ++m) {
    const int i = J::row(m), j = J::col(m);
    double a = lr * e.h[m] + (1.0 + z) * (e.g[i] * dl[j] + dl[i] * e.g[j]) +
               lr * lr * e.g[i] * e.g[j];
    for (std::size_t k = 0; k < F; ++k) {
      a += e.v * sign[k] * f[k]->h[m] / f[k]->v;
      for (std::size_t l = 0; l < F; ++l) {
        const double c =
          (k == l) ? e.v * (e.v - sign[k]) : e.v * e.v * sign[k] * sign[l];
        a += c * gam[k][i] * gam[l][j];
      }
    }
    p.h[m] = pm[0] * a;
  }
  J pm1 = p;
  pm1.v = pm[1];
  return { p, pm1 };
}

//! `x^e` from `lx = log(x)`, for `x > 0`. Its second derivative in `x` has
//! the exact factor `e (e - 1)`, which `exp(e lx)` loses where `x` is small
//! and `e` is close to 1.
inline double
pow_log(double, double lx, double e)
{
  return std::exp(e * lx);
}

template<int N, int O>
Jet<N, O>
pow_log(const Jet<N, O>& x, const Jet<N, O>& lx, const Jet<N, O>& e)
{
  using J = Jet<N, O>;
  const double z = e.v * lx.v, p = std::exp(z);
  std::array<double, N> gx{}; // x' / x
  J y(p);
  for (int i = 0; i < N; ++i) {
    gx[i] = x.g[i] / x.v;
    y.g[i] = p * (e.v * gx[i] + lx.v * e.g[i]);
  }
  for (int k = 0; k < J::hsize; ++k) {
    const int i = J::row(k), j = J::col(k);
    y.h[k] = p * (e.v * (e.v - 1.0) * gx[i] * gx[j] + e.v * x.h[k] / x.v +
                  (1.0 + z) * (e.g[i] * gx[j] + gx[i] * e.g[j]) +
                  lx.v * (lx.v * e.g[i] * e.g[j] + e.h[k]));
  }
  return y;
}

//! `a^t b^(1 - t)` for `a >= 0`, `b > 0` and `t >= 1`, with its derivatives
//! continuous through `a = 0`. There, two of them are infinite (the second
//! derivative in `a` for `1 < t < 2`, the mixed one in `a` and `t` for
//! `t = 1`); they only reach the derivatives along which `a` varies.
inline double
powmix(double a, double b, double t)
{
  return (a > 0.0) ? a * std::exp((t - 1.0) * std::log(a / b)) : 0.0;
}

template<int N, int O>
Jet<N, O>
powmix(const Jet<N, O>& a, const Jet<N, O>& b, const Jet<N, O>& t)
{
  using J = Jet<N, O>;
  const double tv = t.v;
  double f = 0.0;
  std::array<double, 3> d1{};                // partials in (a, b, t)
  std::array<std::array<double, 3>, 3> d2{}; // second partials
  if (a.v > 0.0) {
    const double rho = a.v / b.v, lr = std::log(rho);
    const double e1 = std::exp((tv - 1.0) * lr); // rho^(t - 1)
    const double k = tv * (tv - 1.0) * e1;
    const double at = e1 * (1.0 + tv * lr);
    const double bt = -rho * e1 * (1.0 + (tv - 1.0) * lr);
    f = a.v * e1;
    d1 = { tv * e1, (1.0 - tv) * rho * e1, f * lr };
    d2 = { { { k / a.v, -k / b.v, at },
             { -k / b.v, k * rho / b.v, bt },
             { at, bt, f * lr * lr } } };
  } else {
    const double inf = std::numeric_limits<double>::infinity();
    const bool one = (tv == 1.0);
    d1[0] = one ? 1.0 : 0.0;
    d2[0][0] = (one || tv > 2.0) ? 0.0 : ((tv == 2.0) ? 2.0 / b.v : inf);
    d2[0][2] = d2[2][0] = one ? -inf : 0.0;
  }
  const std::array<const J*, 3> x = { &a, &b, &t };
  J y(f);
  for (int i = 0; i < N; ++i) {
    for (int p = 0; p < 3; ++p) {
      y.g[i] += d1[p] * x[p]->g[i];
    }
  }
  for (int m = 0; m < J::hsize; ++m) {
    const int i = J::row(m), j = J::col(m);
    double s = 0.0;
    for (int p = 0; p < 3; ++p) {
      s += d1[p] * x[p]->h[m];
      for (int q = 0; q < 3; ++q) {
        s += detail::times(detail::times(d2[p][q], x[p]->g[i]), x[q]->g[j]);
      }
    }
    y.h[m] = s;
  }
  return y;
}
}
}

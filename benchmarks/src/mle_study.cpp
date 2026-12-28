// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

// Validation study for parametric maximum-likelihood fits.
//
// - Fits on simulated data against those of the families nested in them.
// - Fits on hard cases against a derivative-free reference: a dense grid over
//   the whole parameter box, then Nelder-Mead from the best grid points. The
//   distinct local maxima on the grid are counted too.
//
// Shortfalls above 0.01 are marked `!!`; the exit code is 1 if there are any.

#include "helpers.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace vinecopulib;
using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace {

constexpr double inf = std::numeric_limits<double>::infinity();

const std::vector<BicopFamily> families = {
  BicopFamily::gaussian, BicopFamily::student, BicopFamily::clayton,
  BicopFamily::gumbel,   BicopFamily::frank,   BicopFamily::joe,
  BicopFamily::bb1,      BicopFamily::bb6,     BicopFamily::bb7,
  BicopFamily::bb8,      BicopFamily::tawn
};

std::string
vec_str(const VectorXd& x)
{
  std::ostringstream s;
  s << std::setprecision(6) << "(";
  for (Eigen::Index i = 0; i < x.size(); ++i)
    s << (i ? ", " : "") << x(i);
  s << ")";
  return s.str();
}

// ------------------------------------------------------------------ data

//! Parameters of `family` at rotation 0 with Kendall's tau `tau` > 0. Families
//! with two or three parameters move along a ray from an independence point;
//! a tau the ray cannot reach is lowered to what it can.
MatrixXd
par_at_tau(BicopFamily family, double tau, double nu)
{
  Bicop bc(family);
  if (bc.get_parameters().size() == 1)
    return bc.tau_to_parameters(tau);
  if (family == BicopFamily::student) {
    MatrixXd p(2, 1);
    p << std::sin(tau * constant::pi / 2), nu;
    return p;
  }
  VectorXd p0, p1;
  switch (family) {
    case BicopFamily::bb1:
      p0 = (VectorXd(2) << 0.0, 1.0).finished();
      p1 = (VectorXd(2) << 3.0, 3.0).finished();
      break;
    case BicopFamily::bb6:
      p0 = (VectorXd(2) << 1.0, 1.0).finished();
      p1 = (VectorXd(2) << 3.0, 3.0).finished();
      break;
    case BicopFamily::bb7:
      p0 = (VectorXd(2) << 1.0, 0.01).finished();
      p1 = (VectorXd(2) << 4.0, 4.0).finished();
      break;
    case BicopFamily::bb8:
      p0 = (VectorXd(2) << 1.0, 0.9).finished();
      p1 = (VectorXd(2) << 8.0, 1.0).finished();
      break;
    case BicopFamily::tawn:
      p0 = (VectorXd(3) << 0.9, 0.6, 1.0).finished();
      p1 = (VectorXd(3) << 0.9, 0.6, 30.0).finished();
      break;
    default:
      throw std::runtime_error("no ray for " + get_family_name(family));
  }
  auto tau_at = [&](double t) {
    return bc.parameters_to_tau(p0 + t * (p1 - p0));
  };
  tau = std::min(tau, 0.98 * tau_at(1.0));
  double lo = 0.0, hi = 1.0;
  for (int i = 0; i < 60; ++i) {
    double mid = (lo + hi) / 2;
    (tau_at(mid) < tau ? lo : hi) = mid;
  }
  return p0 + hi * (p1 - p0);
}

struct Spec
{
  std::vector<BicopFamily> gens; // one family, or two for a 50/50 mixture
  double tau = 0.5;
  MatrixXd par;  // explicit parameters (one generator); overrides tau
  double nu = 4; // Student degrees of freedom
  size_t n = 1000;
  std::string types = "cc";
  bool weighted = false;
  int seed = 1;

  std::string key() const
  {
    std::ostringstream s;
    s << std::setprecision(4);
    for (size_t i = 0; i < gens.size(); ++i)
      s << (i ? "+" : "") << get_family_name(gens[i]);
    if (par.size() > 0) {
      s << vec_str(par);
    } else {
      s << "(tau=" << tau;
      if (gens[0] == BicopFamily::student)
        s << ",nu=" << nu;
      s << ")";
    }
    s << "/n=" << n << "/" << types << (weighted ? "/w" : "") << "/s" << seed;
    return s.str();
  }
};

struct Dataset
{
  MatrixXd u;
  VectorXd w;
  std::vector<std::string> types;
};

Dataset
make(const Spec& s)
{
  Dataset d;
  MatrixXd u(s.n, 2);
  size_t n1 = s.gens.size() == 1 ? s.n : s.n / 2;
  for (size_t g = 0; g < s.gens.size(); ++g) {
    MatrixXd par =
      s.par.size() > 0 ? s.par : par_at_tau(s.gens[g], s.tau, s.nu);
    size_t m = (g == 0) ? n1 : s.n - n1;
    Bicop bc(s.gens[g], 0, par);
    u.middleRows(g == 0 ? 0 : n1, m) =
      bc.simulate(m, false, { s.seed + static_cast<int>(g) });
  }
  d.types = { "c", "c" };
  if (s.types == "dc") {
    u = bench::discretize_first(u);
    d.types = { "d", "c" };
  } else if (s.types == "dd") {
    u = bench::discretize_both(u);
    d.types = { "d", "d" };
  }
  d.u = u;
  if (s.weighted) {
    std::mt19937 gen(static_cast<unsigned>(s.seed));
    std::uniform_real_distribution<double> unif(0.5, 1.5);
    d.w = VectorXd(s.n);
    for (size_t i = 0; i < s.n; ++i)
      d.w(i) = unif(gen);
  }
  return d;
}

// ---------------------------------------------------------- likelihood

//! Weighted log-likelihood; -inf where any density is NaN.
double
loglik(const Bicop& bc, const Dataset& d)
{
  Eigen::ArrayXd l = bc.pdf(d.u).array().log();
  if (d.w.size() > 0)
    l *= d.w.array();
  return l.allFinite() ? l.sum() : -inf;
}

//! The rotations selection tries for the sign of the sample tau.
std::vector<int>
rotations(BicopFamily f, const Dataset& d)
{
  if (tools_stl::is_member(f, bicop_families::rotationless))
    return { 0 };
  double tau = wdm::wdm(d.u.leftCols(2), "tau", d.w)(0, 1);
  return tau > 0 ? std::vector<int>{ 0, 180 } : std::vector<int>{ 90, 270 };
}

Bicop
fit(BicopFamily f, int rot, const Dataset& d)
{
  FitControlsBicop controls({ f }, "mle");
  if (d.w.size() > 0)
    controls.set_weights(d.w);
  Bicop bc(f, rot);
  bc.set_var_types(d.types);
  bc.fit(d.u, controls);
  return bc;
}

// ------------------------------------------------------- nested families

//! `family` contains the one-parameter family `sub` for some values of its
//! other parameters; `free` is the coordinate that holds the parameter of
//! `sub`.
struct Nesting
{
  BicopFamily family;
  BicopFamily sub;
  Eigen::Index free;
};

//! Fits below the fit of a nested family; returns their number.
int
run_nested()
{
  const std::vector<Nesting> nestings = {
    { BicopFamily::bb1, BicopFamily::clayton, 0 },
    { BicopFamily::bb1, BicopFamily::gumbel, 1 },
    { BicopFamily::bb6, BicopFamily::gumbel, 1 },
    { BicopFamily::bb6, BicopFamily::joe, 0 },
    { BicopFamily::bb7, BicopFamily::clayton, 1 },
    { BicopFamily::bb8, BicopFamily::joe, 0 },
    { BicopFamily::tawn, BicopFamily::gumbel, 2 }
  };
  std::vector<Spec> specs;
  for (auto f : families) {
    for (double tau : { 0.1, 0.3, 0.5, 0.7, 0.9 }) {
      for (size_t n : { size_t(200), size_t(1000) }) {
        for (bool weighted : { false, true }) {
          Spec s;
          s.gens = { f };
          s.tau = tau;
          s.n = n;
          s.weighted = weighted;
          specs.push_back(s);
        }
      }
    }
  }
  int checks = 0, n_short = 0;
  for (const auto& s : specs) {
    Dataset d = make(s);
    for (const auto& nest : nestings) {
      for (int rot : rotations(nest.family, d)) {
        Bicop family = fit(nest.family, rot, d);
        Bicop sub = fit(nest.sub, rot, d);
        const double par = sub.get_parameters()(0);
        if (par < family.get_parameters_lower_bounds()(nest.free) ||
            par > family.get_parameters_upper_bounds()(nest.free))
          continue;
        ++checks;
        const double shortfall = loglik(sub, d) - loglik(family, d);
        if (shortfall > 0.01) {
          ++n_short;
          std::cout << s.key() << " | " << family.str() << " below "
                    << sub.str() << " by " << shortfall << " !!" << std::endl;
        }
      }
    }
  }
  std::cout << "nested families: " << checks << " checks, " << n_short
            << " shortfalls\n"
            << std::endl;
  return n_short;
}

// ------------------------------------------------------------- reference

//! The issue #810 reproducers.
std::vector<Spec>
issue_specs()
{
  Spec frank;
  frank.gens = { BicopFamily::frank };
  frank.par = MatrixXd::Constant(1, 1, 8.0);
  frank.n = 2000;
  Spec student;
  student.gens = { BicopFamily::student };
  student.par = (MatrixXd(2, 1) << 0.97, 4.0).finished();
  student.n = 2000;
  // BB7 has a maximum next to its Clayton edge at rotation 180
  Spec gumbel;
  gumbel.gens = { BicopFamily::gumbel };
  gumbel.par = MatrixXd::Constant(1, 1, 9.0);
  gumbel.n = 2000;
  gumbel.seed = 2;
  return { frank, student, gumbel };
}

//! Bounded Nelder-Mead on the unit box (maximization).
std::pair<VectorXd, double>
nelder_mead(const std::function<double(const VectorXd&)>& f,
            const VectorXd& x0,
            double step)
{
  const Eigen::Index p = x0.size();
  auto clamp = [](const VectorXd& x) {
    return VectorXd(x.cwiseMax(0.0).cwiseMin(1.0));
  };
  std::vector<VectorXd> xs(p + 1, clamp(x0));
  std::vector<double> fs(p + 1);
  for (Eigen::Index i = 0; i < p; ++i) {
    xs[i + 1](i) += (xs[i + 1](i) + step <= 1.0) ? step : -step;
  }
  for (Eigen::Index i = 0; i <= p; ++i)
    fs[i] = f(xs[i]);
  for (int it = 0; it < 500; ++it) {
    std::vector<size_t> idx(p + 1);
    for (size_t i = 0; i < idx.size(); ++i)
      idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
      return fs[a] > fs[b];
    });
    std::vector<VectorXd> xs2;
    std::vector<double> fs2;
    for (auto i : idx) {
      xs2.push_back(xs[i]);
      fs2.push_back(fs[i]);
    }
    xs = xs2;
    fs = fs2;
    double spread = 0;
    for (Eigen::Index i = 1; i <= p; ++i)
      spread = std::max(spread, (xs[i] - xs[0]).cwiseAbs().maxCoeff());
    if (spread < 1e-11)
      break;
    VectorXd c = VectorXd::Zero(p);
    for (Eigen::Index i = 0; i < p; ++i)
      c += xs[i] / static_cast<double>(p);
    VectorXd xr = clamp(c + (c - xs[p]));
    double fr = f(xr);
    if (fr > fs[0]) {
      VectorXd xe = clamp(c + 2.0 * (c - xs[p]));
      double fe = f(xe);
      xs[p] = fe > fr ? xe : xr;
      fs[p] = std::max(fe, fr);
    } else if (fr > fs[p - 1]) {
      xs[p] = xr;
      fs[p] = fr;
    } else {
      VectorXd xc = clamp(c + 0.5 * (xs[p] - c));
      double fc = f(xc);
      if (fc > fs[p]) {
        xs[p] = xc;
        fs[p] = fc;
      } else {
        for (Eigen::Index i = 1; i <= p; ++i) {
          xs[i] = xs[0] + 0.5 * (xs[i] - xs[0]);
          fs[i] = f(xs[i]);
        }
      }
    }
  }
  auto best = std::max_element(fs.begin(), fs.end()) - fs.begin();
  return { xs[best], fs[best] };
}

struct Reference
{
  double ll;
  VectorXd par;
  int modes; // distinct local maxima within 1 of the best one
  std::string mode_list;
};

Reference
reference(BicopFamily f, int rot, const Dataset& d)
{
  Bicop bc(f, rot);
  bc.set_var_types(d.types);
  VectorXd lb = bc.get_parameters_lower_bounds();
  VectorXd ub = bc.get_parameters_upper_bounds();
  const Eigen::Index p = lb.size();
  auto theta = [&](const VectorXd& z) {
    return VectorXd((lb.array() + z.array() * (ub - lb).array())
                      .max(lb.array())
                      .min(ub.array()));
  };
  auto obj = [&](const VectorXd& z) {
    bc.set_parameters(theta(z));
    double v = loglik(bc, d);
    return std::isnan(v) ? -inf : v;
  };
  // Chebyshev-Lobatto nodes cluster near the bounds and include them.
  const int k = p == 1 ? 2001 : (p == 2 ? 121 : 41);
  VectorXd nodes(k);
  for (int i = 0; i < k; ++i)
    nodes(i) = (1.0 - std::cos(constant::pi * i / (k - 1))) / 2.0;
  Eigen::Index total = 1;
  for (Eigen::Index j = 0; j < p; ++j)
    total *= k;
  VectorXd vals(total);
  auto index_to_z = [&](Eigen::Index idx) {
    VectorXd z(p);
    for (Eigen::Index j = 0; j < p; ++j) {
      z(j) = nodes(idx % k);
      idx /= k;
    }
    return z;
  };
  for (Eigen::Index idx = 0; idx < total; ++idx)
    vals(idx) = obj(index_to_z(idx));

  // grid local maxima (axis neighbors)
  std::vector<Eigen::Index> maxima;
  const Eigen::Index kk = k;
  Eigen::Index stride[3] = { 1, kk, kk * kk };
  for (Eigen::Index idx = 0; idx < total; ++idx) {
    if (!std::isfinite(vals(idx)))
      continue;
    bool is_max = true;
    Eigen::Index rest = idx;
    for (Eigen::Index j = 0; j < p && is_max; ++j) {
      Eigen::Index pos = rest % k;
      rest /= k;
      if (pos > 0 && vals(idx - stride[j]) > vals(idx))
        is_max = false;
      if (pos < k - 1 && vals(idx + stride[j]) > vals(idx))
        is_max = false;
    }
    if (is_max)
      maxima.push_back(idx);
  }
  std::sort(maxima.begin(), maxima.end(), [&](Eigen::Index a, Eigen::Index b) {
    return vals(a) > vals(b);
  });

  // polish the best grid maxima; distinct maxima within 1 of the best one are
  // reported as modes
  Reference ref;
  ref.ll = -inf;
  ref.modes = 0;
  std::vector<std::pair<VectorXd, double>> polished;
  for (size_t m = 0; m < maxima.size() && m < 5; ++m) {
    polished.push_back(nelder_mead(obj, index_to_z(maxima[m]), 2.0 / k));
    if (polished.back().second > ref.ll) {
      ref.ll = polished.back().second;
      ref.par = theta(polished.back().first);
    }
  }
  std::ostringstream modes;
  std::vector<VectorXd> distinct;
  for (const auto& pm : polished) {
    if (pm.second < ref.ll - 1.0)
      continue;
    bool seen = false;
    for (const auto& z : distinct)
      seen = seen || (z - pm.first).cwiseAbs().maxCoeff() < 1e-3;
    if (!seen) {
      distinct.push_back(pm.first);
      modes << " " << vec_str(theta(pm.first)) << ":" << std::setprecision(8)
            << pm.second;
    }
  }
  ref.modes = static_cast<int>(distinct.size());
  ref.mode_list = modes.str();
  return ref;
}

std::vector<std::pair<Spec, std::vector<BicopFamily>>>
reference_cases()
{
  std::vector<std::pair<Spec, std::vector<BicopFamily>>> cases;
  const std::vector<BicopFamily> multi = {
    BicopFamily::student, BicopFamily::bb1, BicopFamily::bb6,
    BicopFamily::bb7,     BicopFamily::bb8, BicopFamily::tawn
  };
  auto issue = issue_specs();
  cases.push_back({ issue[0], { BicopFamily::clayton, BicopFamily::joe } });
  cases.push_back({ issue[1], { BicopFamily::bb8 } });
  for (const auto& s : issue)
    cases.emplace_back(s, multi);
  for (auto f : { BicopFamily::gaussian,
                  BicopFamily::student,
                  BicopFamily::clayton,
                  BicopFamily::gumbel }) {
    Spec s;
    s.gens = { f };
    s.tau = 0.9;
    cases.emplace_back(s, families);
  }
  for (double tau : { 0.3, 0.6 }) {
    Spec s;
    s.gens = { BicopFamily::clayton, BicopFamily::gumbel };
    s.tau = tau;
    cases.emplace_back(s, multi);
    s.gens = { BicopFamily::frank, BicopFamily::joe };
    cases.emplace_back(s, multi);
  }
  for (auto f : { BicopFamily::gaussian, BicopFamily::frank }) {
    Spec s;
    s.gens = { f };
    s.tau = 0.5;
    cases.emplace_back(s, multi);
  }
  {
    Spec s;
    s.gens = { BicopFamily::tawn };
    s.par = (MatrixXd(3, 1) << 0.9, 0.6, 12.0).finished();
    cases.push_back({ s, { BicopFamily::tawn } });
  }
  for (std::string types : { "dc", "dd" }) {
    Spec s;
    s.gens = { BicopFamily::clayton };
    s.types = types;
    cases.push_back(
      { s, { BicopFamily::clayton, BicopFamily::bb7, BicopFamily::bb8 } });
  }
  {
    Spec s;
    s.gens = { BicopFamily::student };
    s.weighted = true;
    cases.emplace_back(s, multi);
  }
  return cases;
}

//! Fits below the reference; returns their number.
int
run_reference()
{
  int n_short = 0;
  for (const auto& c : reference_cases()) {
    Dataset d = make(c.first);
    for (auto f : c.second) {
      for (int rot : rotations(f, d)) {
        Bicop bc = fit(f, rot, d);
        Reference ref = reference(f, rot, d);
        const double ll = loglik(bc, d);
        const double shortfall = ref.ll - ll;
        n_short += shortfall > 0.01;
        std::cout << c.first.key() << " | " << get_family_name(f) << " " << rot
                  << " | fit " << ll << " " << vec_str(bc.get_parameters())
                  << " | ref " << ref.ll << " " << vec_str(ref.par)
                  << " | shortfall " << shortfall
                  << (shortfall > 0.01 ? " !!" : "") << " | modes " << ref.modes
                  << (ref.modes > 1 ? " [" + ref.mode_list + " ]" : "")
                  << std::endl;
      }
    }
  }
  std::cout << "reference: " << n_short << " shortfalls" << std::endl;
  return n_short;
}

} // namespace

int
main()
{
  std::cout << std::setprecision(8);
  const int n_short = run_nested() + run_reference();
  return n_short > 0;
}

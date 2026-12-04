// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

// Validation study for parametric maximum-likelihood fits.
//
//   mle_study regression <out.json>
//       Fits every parametric family, at the rotations selection tries, to a
//       deterministic collection of correctly specified and misspecified
//       samples (continuous, discrete, weighted), and runs family selection.
//       Records log-likelihoods, parameters, timings and the projected score at
//       the fit, and lists the fits that score below a family they contain.
//   mle_study compare <base.json> <new.json>
//       Compares two regression runs. Every decrease is re-evaluated with the
//       likelihood of the current build at both parameter sets.
//   mle_study reference [<dump-dir>]
//       Targeted cases against a derivative-free reference: a dense grid over
//       the whole parameter box, then Nelder-Mead from the best grid points.
//       Also counts the distinct local maxima on the grid. With a directory,
//       the data of each case is written there as CSV.
//   mle_study audit
//       Evaluates densities and scores on and near the parameter bounds and
//       flags non-finite or trimmed densities and scores that disagree with
//       finite differences.

#include "helpers.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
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
fam_name(BicopFamily f)
{
  return get_family_name(f);
}

BicopFamily
fam_from_name(const std::string& name)
{
  for (auto f : families) {
    if (fam_name(f) == name)
      return f;
  }
  throw std::runtime_error("unknown family " + name);
}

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
      throw std::runtime_error("no ray for " + fam_name(family));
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
  MatrixXd par;      // explicit parameters (one generator); overrides tau
  double nu = 4;     // Student degrees of freedom
  bool flip = false; // u1 -> 1 - u1, for negative dependence
  size_t n = 1000;
  std::string types = "cc";
  bool weighted = false;
  int seed = 1;

  std::string key() const
  {
    std::ostringstream s;
    s << std::setprecision(4);
    for (size_t i = 0; i < gens.size(); ++i)
      s << (i ? "+" : "") << fam_name(gens[i]);
    if (par.size() > 0) {
      s << vec_str(par);
    } else {
      s << "(tau=" << tau;
      if (gens[0] == BicopFamily::student)
        s << ",nu=" << nu;
      s << ")";
    }
    s << (flip ? "/flip" : "") << "/n=" << n << "/" << types
      << (weighted ? "/w" : "") << "/s" << seed;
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
  if (s.flip)
    u.col(0) = 1.0 - u.col(0).array();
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

Bicop
make_bicop(BicopFamily f, int rot, const VectorXd& par, const Dataset& d)
{
  Bicop bc(f, rot);
  bc.set_var_types(d.types);
  if (par.size() > 0) {
    VectorXd p = par.cwiseMax(VectorXd(bc.get_parameters_lower_bounds()))
                   .cwiseMin(VectorXd(bc.get_parameters_upper_bounds()));
    bc.set_parameters(p);
  }
  return bc;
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

//! Max-norm of the projected score of the average log-likelihood, in
//! coordinates scaled to the unit box (continuous data only).
double
projected_score(const Bicop& bc, const Dataset& d)
{
  if (d.types != std::vector<std::string>{ "c", "c" })
    return std::numeric_limits<double>::quiet_NaN();
  MatrixXd s = bc.scores(d.u);
  VectorXd w = d.w.size() > 0 ? d.w : VectorXd::Ones(d.u.rows());
  VectorXd g = (s.transpose() * w) / w.sum();
  VectorXd lb = bc.get_parameters_lower_bounds();
  VectorXd ub = bc.get_parameters_upper_bounds();
  VectorXd par = bc.get_parameters();
  double pg = 0.0;
  for (Eigen::Index k = 0; k < g.size(); ++k) {
    double gz = g(k) * (ub(k) - lb(k));
    double z = (par(k) - lb(k)) / (ub(k) - lb(k));
    if ((z <= 1e-12 && gz < 0) || (z >= 1 - 1e-12 && gz > 0))
      gz = 0.0;
    pg = std::max(pg, std::fabs(gz));
  }
  return pg;
}

struct Fit
{
  double ll;
  VectorXd par;
  double ms;
  double pg;
};

Fit
fit(BicopFamily f, int rot, const Dataset& d)
{
  FitControlsBicop controls({ f }, "mle");
  if (d.w.size() > 0)
    controls.set_weights(d.w);
  Bicop bc = make_bicop(f, rot, VectorXd(), d);
  auto t0 = std::chrono::steady_clock::now();
  bc.fit(d.u, controls);
  auto t1 = std::chrono::steady_clock::now();
  Fit res;
  res.ll = loglik(bc, d);
  res.par = bc.get_parameters();
  res.ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
  res.pg = projected_score(bc, d);
  return res;
}

//! a number from the JSON output, where non-finite values are written as null
double
num(const nlohmann::json& j)
{
  return j.is_null() ? -inf : j.get<double>();
}

// ------------------------------------------------------- nested families

//! A one-parameter family `sub` on an edge of the parameter box of `family`:
//! `family` at `point`, with coordinate `free` set to the parameter of `sub`.
//! BB7 contains Joe only in the limit delta -> 0; its edge is delta = 0.01.
struct Nesting
{
  BicopFamily family;
  BicopFamily sub;
  VectorXd point;
  Eigen::Index free;
};

std::vector<Nesting>
nestings()
{
  auto pt = [](double a, double b) { return (VectorXd(2) << a, b).finished(); };
  return { { BicopFamily::bb1, BicopFamily::clayton, pt(0, 1), 0 },
           { BicopFamily::bb1, BicopFamily::gumbel, pt(0, 1), 1 },
           { BicopFamily::bb6, BicopFamily::gumbel, pt(1, 1), 1 },
           { BicopFamily::bb6, BicopFamily::joe, pt(1, 1), 0 },
           { BicopFamily::bb7, BicopFamily::clayton, pt(1, 1), 1 },
           { BicopFamily::bb7, BicopFamily::joe, pt(1, 0.01), 0 },
           { BicopFamily::bb8, BicopFamily::joe, pt(1, 1), 0 },
           { BicopFamily::tawn,
             BicopFamily::gumbel,
             (VectorXd(3) << 1, 1, 1).finished(),
             2 } };
}

//! For every nesting whose sub-family fit lies inside the box of the larger
//! family: the larger family's fit, its log-likelihood at the sub-family fit,
//! and the sub-family's own.
nlohmann::json
nested_checks(const std::string& key,
              const Dataset& d,
              const std::map<std::pair<BicopFamily, int>, Fit>& fits)
{
  nlohmann::json out = nlohmann::json::array();
  for (const auto& nest : nestings()) {
    for (int rot : rotations(nest.family, d)) {
      auto big = fits.find({ nest.family, rot });
      auto sub = fits.find({ nest.sub, rot });
      if (big == fits.end() || sub == fits.end())
        continue;
      Bicop bc(nest.family);
      const double par = sub->second.par(0);
      if (par < bc.get_parameters_lower_bounds()(nest.free) ||
          par > bc.get_parameters_upper_bounds()(nest.free))
        continue;
      VectorXd p = nest.point;
      p(nest.free) = par;
      out.push_back(
        { { "data", key },
          { "family", fam_name(nest.family) },
          { "sub", fam_name(nest.sub) },
          { "rotation", rot },
          { "loglik", big->second.ll },
          { "edge_loglik", loglik(make_bicop(nest.family, rot, p, d), d) },
          { "sub_loglik", sub->second.ll } });
    }
  }
  return out;
}

//! Prints the nested-family checks of a regression run: fits below the larger
//! family's log-likelihood at the sub-family fit by more than `tol`
//! (optimization), and edges where the two families' log-likelihoods differ
//! by more than `tol` (evaluation).
void
report_nested(const nlohmann::json& nested, double tol, const std::string& tag)
{
  struct Count
  {
    int checks = 0, short_fits = 0, mismatches = 0;
    double max_short = 0, max_mismatch = 0;
  };
  std::map<std::string, Count> counts;
  std::vector<std::string> lines;
  for (const auto& c : nested) {
    const std::string pair =
      c["family"].get<std::string>() + " >= " + c["sub"].get<std::string>();
    auto& n = counts[pair];
    n.checks++;
    const double edge = num(c["edge_loglik"]);
    const double shortfall = edge - num(c["loglik"]);
    const double mismatch = std::fabs(edge - num(c["sub_loglik"]));
    if (shortfall > tol) {
      n.short_fits++;
      std::ostringstream line;
      line << std::setprecision(6) << c["data"].get<std::string>() << " | "
           << pair << " " << c["rotation"].get<int>() << ": short by "
           << shortfall;
      lines.push_back(line.str());
    }
    if (std::isfinite(shortfall))
      n.max_short = std::max(n.max_short, shortfall);
    if (mismatch > tol)
      n.mismatches++;
    if (std::isfinite(mismatch))
      n.max_mismatch = std::max(n.max_mismatch, mismatch);
  }
  std::cout << "\nnested families (" << tag << "), tolerance " << tol << "\n"
            << std::left << std::setw(20) << "  family >= sub" << std::right
            << std::setw(8) << "checks" << std::setw(8) << "short"
            << std::setw(12) << "max short" << std::setw(10) << "mismatch"
            << std::setw(13) << "max mismatch"
            << "\n";
  for (const auto& kv : counts) {
    const auto& n = kv.second;
    std::cout << "  " << std::left << std::setw(18) << kv.first << std::right
              << std::setw(8) << n.checks << std::setw(8) << n.short_fits
              << std::setw(12) << std::setprecision(4) << n.max_short
              << std::setw(10) << n.mismatches << std::setw(13)
              << n.max_mismatch << "\n";
  }
  for (const auto& l : lines)
    std::cout << "    " << l << "\n";
}

// ------------------------------------------------------------ case lists

std::vector<Spec>
regression_specs()
{
  std::vector<Spec> specs;
  auto add = [&](Spec s) {
    for (size_t n : { size_t(200), size_t(1000) }) {
      s.n = n;
      specs.push_back(s);
    }
  };
  for (auto f : families) {
    for (double tau : { 0.2, 0.5, 0.8 }) {
      Spec s;
      s.gens = { f };
      s.tau = tau;
      add(s);
    }
  }
  for (auto f : { BicopFamily::gaussian,
                  BicopFamily::clayton,
                  BicopFamily::gumbel,
                  BicopFamily::bb1 }) {
    Spec s;
    s.gens = { f };
    s.tau = 0.1;
    add(s);
  }
  for (auto f : { BicopFamily::gaussian,
                  BicopFamily::student,
                  BicopFamily::clayton,
                  BicopFamily::gumbel,
                  BicopFamily::joe,
                  BicopFamily::bb1 }) {
    Spec s;
    s.gens = { f };
    s.tau = 0.9;
    add(s);
  }
  for (auto f : { BicopFamily::clayton,
                  BicopFamily::gumbel,
                  BicopFamily::frank,
                  BicopFamily::bb7 }) {
    Spec s;
    s.gens = { f };
    s.tau = 0.5;
    s.flip = true;
    add(s);
  }
  {
    Spec s;
    s.gens = { BicopFamily::student };
    s.nu = 10;
    add(s);
  }
  for (double tau : { 0.3, 0.6 }) {
    Spec s;
    s.gens = { BicopFamily::clayton, BicopFamily::gumbel };
    s.tau = tau;
    add(s);
    s.gens = { BicopFamily::frank, BicopFamily::joe };
    add(s);
  }
  // discrete and weighted subsets
  for (auto f : { BicopFamily::gaussian,
                  BicopFamily::clayton,
                  BicopFamily::gumbel,
                  BicopFamily::frank,
                  BicopFamily::bb7,
                  BicopFamily::bb8 }) {
    for (std::string types : { "dc", "dd" }) {
      Spec s;
      s.gens = { f };
      s.types = types;
      specs.push_back(s);
    }
  }
  for (auto f : { BicopFamily::gaussian,
                  BicopFamily::student,
                  BicopFamily::clayton,
                  BicopFamily::bb1,
                  BicopFamily::bb7,
                  BicopFamily::tawn }) {
    Spec s;
    s.gens = { f };
    s.weighted = true;
    specs.push_back(s);
  }
  return specs;
}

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

// ------------------------------------------------------------ regression

int
run_regression(const std::string& out)
{
  nlohmann::json fits = nlohmann::json::array();
  nlohmann::json selects = nlohmann::json::array();
  nlohmann::json nested = nlohmann::json::array();
  auto specs = regression_specs();
  for (const auto& s : issue_specs())
    specs.push_back(s);
  for (const auto& s : specs) {
    Dataset d = make(s);
    std::cerr << s.key() << std::endl;
    std::map<std::pair<BicopFamily, int>, Fit> by_family;
    for (auto f : families) {
      for (int rot : rotations(f, d)) {
        Fit r = fit(f, rot, d);
        by_family[{ f, rot }] = r;
        fits.push_back(
          { { "data", s.key() },
            { "family", fam_name(f) },
            { "rotation", rot },
            { "loglik", r.ll },
            { "par",
              std::vector<double>(r.par.data(), r.par.data() + r.par.size()) },
            { "ms", r.ms },
            { "pg",
              std::isnan(r.pg) ? nlohmann::json() : nlohmann::json(r.pg) } });
      }
    }
    for (const auto& c : nested_checks(s.key(), d, by_family))
      nested.push_back(c);
    FitControlsBicop controls(bicop_families::parametric, "mle");
    if (d.w.size() > 0)
      controls.set_weights(d.w);
    Bicop bc;
    bc.set_var_types(d.types);
    auto t0 = std::chrono::steady_clock::now();
    bc.select(d.u, controls);
    auto t1 = std::chrono::steady_clock::now();
    selects.push_back(
      { { "data", s.key() },
        { "family", fam_name(bc.get_family()) },
        { "rotation", bc.get_rotation() },
        { "loglik", bc.get_loglik() },
        { "ms", std::chrono::duration<double, std::milli>(t1 - t0).count() } });
  }
  std::ofstream(out) << nlohmann::json{
    { "fits", fits }, { "selects", selects }, { "nested", nested }
  }.dump(1);
  std::cout << "wrote " << out << " (" << fits.size() << " fits, "
            << selects.size() << " selections)" << std::endl;
  report_nested(nested, 0.01, out);
  return 0;
}

// --------------------------------------------------------------- compare

int
run_compare(const std::string& base_file, const std::string& new_file)
{
  nlohmann::json base, cur;
  std::ifstream(base_file) >> base;
  std::ifstream(new_file) >> cur;
  std::map<std::string, Spec> specs;
  for (const auto& s : regression_specs())
    specs[s.key()] = s;
  for (const auto& s : issue_specs())
    specs[s.key()] = s;

  auto fit_key = [](const nlohmann::json& f) {
    return f["data"].get<std::string>() + "|" + f["family"].get<std::string>() +
           "|" + std::to_string(f["rotation"].get<int>());
  };
  std::map<std::string, nlohmann::json> base_fits;
  for (const auto& f : base["fits"])
    base_fits[fit_key(f)] = f;

  struct Stats
  {
    int n = 0, better = 0, worse = 0;
    double max_gain = 0, max_loss = 0, ms_base = 0, ms_new = 0;
    double max_pg_base = 0, max_pg_new = 0;
  };
  std::map<std::string, Stats> stats;
  std::vector<std::string> worse_lines;
  for (const auto& f : cur["fits"]) {
    auto it = base_fits.find(fit_key(f));
    if (it == base_fits.end())
      continue;
    const auto& b = it->second;
    auto& st = stats[f["family"].get<std::string>()];
    double llb = num(b["loglik"]), lln = num(f["loglik"]);
    double diff = lln - llb;
    st.n++;
    st.ms_base += b["ms"].get<double>();
    st.ms_new += f["ms"].get<double>();
    if (!b["pg"].is_null())
      st.max_pg_base = std::max(st.max_pg_base, num(b["pg"]));
    if (!f["pg"].is_null())
      st.max_pg_new = std::max(st.max_pg_new, num(f["pg"]));
    if (std::isnan(diff)) {
      diff = 0.0;
    }
    if (diff > 0.01) {
      st.better++;
      st.max_gain = std::max(st.max_gain, diff);
    }
    if (!std::isfinite(llb) || !std::isfinite(lln) ||
        diff < -1e-8 * (1 + std::fabs(llb))) {
      st.worse++;
      if (std::isfinite(diff))
        st.max_loss = std::max(st.max_loss, -diff);
      // re-evaluate both parameter sets with this build's likelihood
      const Spec& s = specs.at(f["data"].get<std::string>());
      Dataset d = make(s);
      auto fam = fam_from_name(f["family"]);
      int rot = f["rotation"];
      auto pb = b["par"].get<std::vector<double>>();
      auto pn = f["par"].get<std::vector<double>>();
      double eb = loglik(
        make_bicop(fam, rot, Eigen::Map<VectorXd>(pb.data(), pb.size()), d), d);
      double en = loglik(
        make_bicop(fam, rot, Eigen::Map<VectorXd>(pn.data(), pn.size()), d), d);
      std::ostringstream line;
      line << std::setprecision(8) << fit_key(f) << ": base " << llb << " new "
           << lln << " | re-evaluated base " << eb << " new " << en;
      worse_lines.push_back(line.str());
    }
  }
  std::cout << std::left << std::setw(10) << "family" << std::right
            << std::setw(6) << "fits" << std::setw(8) << ">0.01" << std::setw(8)
            << "worse" << std::setw(12) << "max gain" << std::setw(12)
            << "max loss" << std::setw(11) << "pg base" << std::setw(11)
            << "pg new" << std::setw(10) << "ms base" << std::setw(10)
            << "ms new"
            << "\n";
  for (const auto& kv : stats) {
    const auto& st = kv.second;
    std::cout << std::left << std::setw(10) << kv.first << std::right
              << std::setw(6) << st.n << std::setw(8) << st.better
              << std::setw(8) << st.worse << std::setw(12)
              << std::setprecision(4) << st.max_gain << std::setw(12)
              << st.max_loss << std::setw(11) << st.max_pg_base << std::setw(11)
              << st.max_pg_new << std::setw(10) << std::setprecision(5)
              << st.ms_base << std::setw(10) << st.ms_new << "\n";
  }
  std::cout << "\nlog-likelihood decreases:\n";
  for (const auto& l : worse_lines)
    std::cout << "  " << l << "\n";

  std::map<std::string, nlohmann::json> base_sel;
  for (const auto& s : base["selects"])
    base_sel[s["data"].get<std::string>()] = s;
  std::cout << "\nselection changes:\n";
  double ms_b = 0, ms_n = 0;
  for (const auto& s : cur["selects"]) {
    auto it = base_sel.find(s["data"].get<std::string>());
    if (it == base_sel.end())
      continue;
    const auto& b = it->second;
    ms_b += b["ms"].get<double>();
    ms_n += s["ms"].get<double>();
    if (b["family"] != s["family"] || b["rotation"] != s["rotation"]) {
      std::cout << "  " << s["data"].get<std::string>() << ": "
                << b["family"].get<std::string>() << " "
                << b["rotation"].get<int>() << " (" << num(b["loglik"])
                << ") -> " << s["family"].get<std::string>() << " "
                << s["rotation"].get<int>() << " (" << num(s["loglik"])
                << ")\n";
    }
  }
  std::cout << "\nselection time: base " << ms_b << " ms, new " << ms_n
            << " ms\n";
  for (const auto& run :
       { std::make_pair(&base, "base"), std::make_pair(&cur, "new") }) {
    if (run.first->contains("nested"))
      report_nested((*run.first)["nested"], 0.01, run.second);
  }
  return 0;
}

// ------------------------------------------------------------- reference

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
  Bicop bc = make_bicop(f, rot, VectorXd(), d);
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

int
run_reference(const std::string& dump_dir)
{
  std::cout << std::setprecision(8);
  for (const auto& c : reference_cases()) {
    Dataset d = make(c.first);
    if (!dump_dir.empty()) {
      std::string file = c.first.key();
      std::replace_if(
        file.begin(),
        file.end(),
        [](char ch) { return !std::isalnum(static_cast<unsigned char>(ch)); },
        '_');
      std::string path = dump_dir;
      path += "/" + file + ".csv";
      std::ofstream out(path);
      out << std::setprecision(17);
      for (Eigen::Index i = 0; i < d.u.rows(); ++i) {
        for (Eigen::Index j = 0; j < d.u.cols(); ++j)
          out << (j ? "," : "") << d.u(i, j);
        if (d.w.size() > 0)
          out << "," << d.w(i);
        out << "\n";
      }
    }
    for (auto f : c.second) {
      for (int rot : rotations(f, d)) {
        Fit r = fit(f, rot, d);
        Reference ref = reference(f, rot, d);
        double shortfall = ref.ll - r.ll;
        std::cout << c.first.key() << " | " << fam_name(f) << " " << rot
                  << " | fit " << r.ll << " " << vec_str(r.par) << " | ref "
                  << ref.ll << " " << vec_str(ref.par) << " | shortfall "
                  << shortfall << (shortfall > 0.01 ? " !!" : "") << " | modes "
                  << ref.modes
                  << (ref.modes > 1 ? " [" + ref.mode_list + " ]" : "")
                  << std::endl;
      }
    }
  }
  return 0;
}

// ----------------------------------------------------------------- audit

int
run_audit()
{
  const std::vector<double> grid1 = { 1e-10,    1e-8,     1e-6,     1e-4,
                                      1e-2,     0.1,      0.3,      0.5,
                                      0.7,      0.9,      1 - 1e-2, 1 - 1e-4,
                                      1 - 1e-6, 1 - 1e-8, 1 - 1e-10 };
  MatrixXd u(grid1.size() * grid1.size(), 2);
  for (size_t i = 0; i < grid1.size(); ++i) {
    for (size_t j = 0; j < grid1.size(); ++j) {
      u(i * grid1.size() + j, 0) = grid1[i];
      u(i * grid1.size() + j, 1) = grid1[j];
    }
  }
  const std::vector<double> zs = { 0.0,  1e-8, 1e-4,     0.1,      0.25, 0.5,
                                   0.75, 0.9,  1 - 1e-4, 1 - 1e-8, 1.0 };
  const double dmin = std::numeric_limits<double>::min();
  const double dmax = std::numeric_limits<double>::max();

  for (auto f : families) {
    Bicop proto(f);
    VectorXd lb = proto.get_parameters_lower_bounds();
    VectorXd ub = proto.get_parameters_upper_bounds();
    const Eigen::Index p = lb.size();
    Eigen::Index total = 1;
    for (Eigen::Index j = 0; j < p; ++j)
      total *= static_cast<Eigen::Index>(zs.size());
    int n_nan = 0, n_low = 0, n_high = 0, n_score = 0, n_score_nf = 0;
    int n_core = 0;
    std::map<std::string, int> examples;
    // flags with both arguments in [1e-6, 1 - 1e-6] are listed first
    auto note = [&](const std::string& what,
                    const VectorXd& par,
                    double u1,
                    double u2,
                    const std::string& extra) {
      const bool core =
        std::min(std::min(u1, u2), 1 - std::max(u1, u2)) >= 1e-6;
      n_core += core;
      std::ostringstream s;
      s << what << (core ? " [core]" : "") << " at par " << vec_str(par)
        << " u (" << u1 << ", " << u2 << ")" << extra;
      if (examples[what + (core ? "c" : "")]++ < 4)
        std::cout << "  " << fam_name(f) << ": " << s.str() << "\n";
    };
    for (Eigen::Index idx = 0; idx < total; ++idx) {
      VectorXd par(p);
      Eigen::Index rest = idx;
      for (Eigen::Index j = 0; j < p; ++j) {
        par(j) = lb(j) + zs[rest % zs.size()] * (ub(j) - lb(j));
        rest /= static_cast<Eigen::Index>(zs.size());
      }
      par = par.cwiseMax(lb).cwiseMin(ub);
      Bicop bc(f, 0, par);
      VectorXd pdf = bc.pdf(u);
      for (Eigen::Index i = 0; i < u.rows(); ++i) {
        if (std::isnan(pdf(i))) {
          n_nan++;
          note("NaN density", par, u(i, 0), u(i, 1), "");
        } else if (pdf(i) <= dmin) {
          n_low++;
          note("density <= DBL_MIN", par, u(i, 0), u(i, 1), "");
        } else if (pdf(i) >= dmax) {
          n_high++;
          note("density >= DBL_MAX", par, u(i, 0), u(i, 1), "");
        }
      }
      // scores against Richardson-extrapolated differences of log(pdf),
      // one-sided at the bounds; only where densities are representable
      for (Eigen::Index k = 0; k < p; ++k) {
        VectorXd score = bc.logpdf_deriv(u, "par" + std::to_string(k + 1));
        double h = 1e-5 * (ub(k) - lb(k));
        auto logpdf_at = [&](double step) {
          VectorXd q = par;
          q(k) += step;
          Bicop b2(f, 0, q.cwiseMax(lb).cwiseMin(ub));
          return VectorXd(b2.pdf(u).array().log());
        };
        auto diff = [&](double hh) {
          if (par(k) - hh < lb(k))
            return VectorXd((logpdf_at(hh) - logpdf_at(0)) / hh);
          if (par(k) + hh > ub(k))
            return VectorXd((logpdf_at(0) - logpdf_at(-hh)) / hh);
          return VectorXd((logpdf_at(hh) - logpdf_at(-hh)) / (2 * hh));
        };
        bool one_sided = (par(k) - h < lb(k)) || (par(k) + h > ub(k));
        VectorXd d1 = diff(h), d2 = diff(h / 2);
        VectorXd rich =
          one_sided ? VectorXd(2 * d2 - d1) : VectorXd((4 * d2 - d1) / 3);
        for (Eigen::Index i = 0; i < u.rows(); ++i) {
          if (!(pdf(i) > dmin && pdf(i) < dmax))
            continue;
          if (!std::isfinite(score(i))) {
            n_score_nf++;
            note("non-finite score par" + std::to_string(k + 1),
                 par,
                 u(i, 0),
                 u(i, 1),
                 "");
            continue;
          }
          double scale = std::max(1.0, std::fabs(rich(i)));
          bool fd_stable = std::fabs(d1(i) - d2(i)) < 1e-3 * scale;
          if (fd_stable && std::fabs(score(i) - rich(i)) > 1e-4 * scale) {
            n_score++;
            std::ostringstream extra;
            extra << std::setprecision(8) << ": analytic " << score(i) << " fd "
                  << rich(i);
            note("score mismatch par" + std::to_string(k + 1),
                 par,
                 u(i, 0),
                 u(i, 1),
                 extra.str());
          }
        }
      }
    }
    std::cout << fam_name(f) << ": NaN " << n_nan << ", <=DBL_MIN " << n_low
              << ", >=DBL_MAX " << n_high << ", non-finite scores "
              << n_score_nf << ", score mismatches " << n_score << " (of "
              << total * u.rows() << " points; " << n_core
              << " flags in the core)\n\n";
  }
  return 0;
}

} // namespace

int
main(int argc, char** argv)
{
  try {
    std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "regression" && argc > 2)
      return run_regression(argv[2]);
    if (mode == "compare" && argc > 3)
      return run_compare(argv[2], argv[3]);
    if (mode == "reference")
      return run_reference(argc > 2 ? argv[2] : "");
    if (mode == "audit")
      return run_audit();
    std::cerr << "usage: mle_study regression <out.json> | compare <base.json> "
                 "<new.json> | reference [<dump-dir>] | audit\n";
  } catch (const std::exception& e) {
    std::cerr << e.what() << "\n";
  }
  return 1;
}

// copulas for the confirmation: none was used to choose or to check a rule before. The first 12 are parametric ("standard"), the rest are not.
#pragma once
#include "cop.hpp"
#include <algorithm>
// a table of an increasing cdf, for its inverse
struct Quantile { std::vector<double> x, F; double operator()(double p) const { size_t i = std::lower_bound(F.begin(), F.end(), p) - F.begin(); i = std::min(std::max<size_t>(i, 1), F.size() - 1); const double d = F[i] - F[i - 1]; return d > 0 ? x[i - 1] + (x[i] - x[i - 1]) * (p - F[i - 1]) / d : x[i]; } };
inline Quantile tabulate(const std::function<double(double)>& f, double lo, double hi, int m = 8000) { Quantile q; double s = 0, prev = f(lo); q.x.push_back(lo); q.F.push_back(0); for (int i = 1; i <= m; ++i) { const double x = lo + (hi - lo) * i / m, v = f(x); s += .5 * (v + prev) * (hi - lo) / m; prev = v; q.x.push_back(x); q.F.push_back(s); } for (double& v : q.F) v /= s; return q; }
// Y = m(U) + sd(U) Z
inline Cop regression(const std::string& nm, std::function<double(double)> m, std::function<double(double)> sd) {
  const int G = 400; auto fy = [=](double y) { double s = 0; for (int i = 0; i < G; ++i) { const double u = (i + .5) / G; s += nd(y - m(u), sd(u)); } return s / G; };
  auto Q = std::make_shared<Quantile>(tabulate(fy, -8, 8)); Cop c; c.name = nm;
  c.pdf = [=](const Eigen::MatrixXd& u) { Eigen::VectorXd r(u.rows()); for (int i = 0; i < u.rows(); ++i) { const double y = (*Q)(u(i, 1)); r(i) = nd(y - m(u(i, 0)), sd(u(i, 0))) / fy(y); } return r; };
  c.sim = [=](int n, uint64_t s) { RNG g(s); std::uniform_real_distribution<> U; std::normal_distribution<> N; Eigen::MatrixXd x(n, 2); for (int i = 0; i < n; ++i) { x(i, 0) = U(g); const double y = m(x(i, 0)) + sd(x(i, 0)) * N(g); const auto& q = *Q; size_t k = std::min<size_t>(std::max<size_t>(std::lower_bound(q.x.begin(), q.x.end(), y) - q.x.begin(), 1), q.x.size() - 1); x(i, 1) = q.F[k - 1] + (q.F[k] - q.F[k - 1]) * (y - q.x[k - 1]) / (q.x[k] - q.x[k - 1]); } return x; };
  return c; }
// a joint density f(x, y) with equal, known margins g
inline Cop joint(const std::string& nm, std::function<double(double, double)> f, std::function<double(double)> g, std::function<void(RNG&, double&, double&)> draw, double lim) {
  auto Q = std::make_shared<Quantile>(tabulate(g, -lim, lim)); Cop c; c.name = nm; const double mass = 1;
  c.pdf = [=](const Eigen::MatrixXd& u) { Eigen::VectorXd r(u.rows()); for (int i = 0; i < u.rows(); ++i) { const double x = (*Q)(u(i, 0)), y = (*Q)(u(i, 1)); r(i) = mass * f(x, y) / (g(x) * g(y)); } return r; };
  c.sim = [=](int n, uint64_t s) { RNG e(s); Eigen::MatrixXd x(n, 2); const auto& q = *Q; for (int i = 0; i < n; ++i) { double v[2]; draw(e, v[0], v[1]); for (int j = 0; j < 2; ++j) { size_t k = std::min<size_t>(std::max<size_t>(std::lower_bound(q.x.begin(), q.x.end(), v[j]) - q.x.begin(), 1), q.x.size() - 1); x(i, j) = q.F[k - 1] + (q.F[k] - q.F[k - 1]) * (v[j] - q.x[k - 1]) / (q.x[k] - q.x[k - 1]); } } return x; };
  return c; }
inline Cop circle(double s) { char nm[64]; snprintf(nm, 64, "circle(%.2f)", s); const int G = 240;
  auto f = [=](double x, double y) { double t = 0; for (int i = 0; i < G; ++i) { const double a = 2 * M_PI * i / G; t += nd(x - std::cos(a), s) * nd(y - std::sin(a), s); } return t / G; }; auto g = [=](double x) { double t = 0; for (int i = 0; i < G; ++i) t += nd(x - std::cos(2 * M_PI * i / G), s); return t / G; };
  return joint(nm, f, g, [=](RNG& e, double& x, double& y) { std::uniform_real_distribution<> U; std::normal_distribution<> N; const double a = 2 * M_PI * U(e); x = std::cos(a) + s * N(e); y = std::sin(a) + s * N(e); }, 1 + 7 * s); }
// clusters with equal weights at (m_i, m_p(i)), p a permutation, so that the margins agree
inline Cop clusters(const std::string& nm, std::vector<double> m, std::vector<int> p, double s) { const int K = (int)m.size();
  return joint(nm, [=](double x, double y) { double t = 0; for (int i = 0; i < K; ++i) t += nd(x - m[i], s) * nd(y - m[p[i]], s); return t / K; }, [=](double x) { double t = 0; for (int i = 0; i < K; ++i) t += nd(x - m[i], s); return t / K; },
    [=](RNG& e, double& x, double& y) { std::uniform_int_distribution<> I(0, K - 1); std::normal_distribution<> N; const int i = I(e); x = m[i] + s * N(e); y = m[p[i]] + s * N(e); }, 6); }
inline Cop mix(const std::string& nm, double p, Cop a, Cop b) { Cop c; c.name = nm; c.pdf = [=](const Eigen::MatrixXd& u) -> Eigen::VectorXd { return p * a.pdf(u) + (1 - p) * b.pdf(u); };
  c.sim = [=](int n, uint64_t s) { Eigen::MatrixXd x = a.sim(n, s), y = b.sim(n, s + 77); RNG g(s); std::uniform_real_distribution<> U; for (int i = 0; i < n; ++i) if (U(g) >= p) x.row(i) = y.row(i); return x; }; return c; }
inline std::vector<Cop> held_cops() {
  using F = vinecopulib::BicopFamily; std::vector<Cop> v;
  v.push_back(par("bb1(.6,1.4)", F::bb1, 0, { .6, 1.4 })); v.push_back(par("bb7(1.6,1)", F::bb7, 0, { 1.6, 1 })); v.push_back(par("bb8(4,.7)", F::bb8, 0, { 4, .7 })); v.push_back(par("tawn(.3,.95,3)", F::tawn, 0, { .3, .95, 3 }));
  v.push_back(par("joe90(2.2)", F::joe, 90, { 2.2 })); v.push_back(par("clayton180(2)", F::clayton, 180, { 2 })); v.push_back(par("gumbel270(2.2)", F::gumbel, 270, { 2.2 })); v.push_back(par("gauss(-.35)", F::gaussian, 0, { -.35 }));
  v.push_back(par("t(-.6,6)", F::student, 0, { -.6, 6 })); v.push_back(par("frank(-2.5)", F::frank, 0, { -2.5 })); v.push_back(par("t(.1,3)", F::student, 0, { .1, 3 })); v.push_back(par("bb6(1.5,1.5)", F::bb6, 0, { 1.5, 1.5 }));
  v.push_back(mix("clay4+clay4_90", .5, par("", F::clayton, 0, { 4 }), par("", F::clayton, 90, { 4 }))); v.push_back(mix(".7clay3+clay3_270", .7, par("", F::clayton, 0, { 3 }), par("", F::clayton, 270, { 3 })));
  v.push_back(mix("clay3+clay3_180", .5, par("", F::clayton, 0, { 3 }), par("", F::clayton, 180, { 3 }))); v.push_back(mix("t(.8,4)+t(-.5,4)", .5, par("", F::student, 0, { .8, 4 }), par("", F::student, 0, { -.5, 4 })));
  v.push_back(circle(.1)); v.push_back(circle(.3));
  auto con = [](double s) { return [s](double) { return s; }; }; auto sine = [](double f) { return [f](double u) { return std::sin(2 * M_PI * f * u); }; };
  v.push_back(regression("sine(1,.3)", sine(1), con(.3))); v.push_back(regression("sine(1.5,.2)", sine(1.5), con(.2))); v.push_back(regression("sine(2.5,.3)", sine(2.5), con(.3))); v.push_back(regression("sine(1,1)", sine(1), con(1)));
  v.push_back(regression("parabola(.1)", [](double u) { return (2 * u - 1) * (2 * u - 1); }, con(.1))); v.push_back(regression("parabola(.4)", [](double u) { return (2 * u - 1) * (2 * u - 1); }, con(.4)));
  v.push_back(regression("scale", [](double) { return 0.; }, [](double u) { return .2 + 1.6 * std::fabs(u - .5); })); v.push_back(regression("step(.3)", [](double u) { return u < .35 ? 0. : u < .75 ? 1. : .3; }, con(.3)));
  v.push_back(clusters("clusters3", { -1.5, 0, 1.5 }, { 1, 2, 0 }, .4)); v.push_back(clusters("clusters4", { -1.8, -.6, .6, 1.8 }, { 1, 3, 0, 2 }, .35));
  for (auto& c : v) c.truth = svd_truth(c); return v; }

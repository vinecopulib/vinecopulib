// tll fits of one sample over many bandwidth factors at once, sharing the distances. Same numbers as the library.
// Needs -fno-access-control.
#pragma once
#include <vinecopulib.hpp>
using namespace vinecopulib;
struct Target { const Eigen::MatrixXd *g, *t; const Eigen::VectorXd *cg, *lt; };          // grid and test points, density and log density there
struct Loss { double l1, kl, ll, npars; };
inline const char* method_name(int m) { static const char* s[] = { "constant", "linear", "quadratic" }; return s[m]; }
inline double method_mult(int m, double n) { return m == 0 ? std::pow(n, -1. / 3) : 1.5 * std::pow(n, m == 1 ? -1. / 3 : -1. / 5); }
// u: pseudo-observations; fac[m]: the bandwidth factors of method m; the result has the same layout
inline std::vector<std::vector<Loss>> curves(const Eigen::MatrixXd& u, double cor, const std::vector<std::vector<double>>& fac, const Target& T) {
  const int n = (int)u.rows(), G = 30; const double reg = TllBicop::regularization(); cor = std::min(std::max(cor, -.95), .95);
  TllBicop model; const Eigen::VectorXd gp = model.make_normal_grid(G); const Eigen::MatrixXd zg = tools_stats::qnorm(tools_eigen::expand_grid(gp)), zd = tools_stats::qnorm(u);
  const double q = std::sqrt(1 - cor * cor); auto white = [&](const Eigen::MatrixXd& z) { Eigen::ArrayXXd w(z.rows(), 2); w.col(0) = z.col(0).array(); w.col(1) = (z.col(1).array() - cor * z.col(0).array()) / q; return w; };
  const Eigen::ArrayXXd wg = white(zg), w0 = white(zd); std::vector<int> o(n); std::iota(o.begin(), o.end(), 0); std::sort(o.begin(), o.end(), [&](int a, int b) { return w0(a, 0) < w0(b, 0); });
  Eigen::ArrayXXd wd(n, 2); for (int i = 0; i < n; ++i) wd.row(i) = w0.row(o[i]);
  const int M = G * G; struct Pt { double s; int m, k; }; std::vector<Pt> pts; for (int m = 0; m < 3; ++m) for (int k = 0; k < (int)fac[m].size(); ++k) pts.push_back({ fac[m][k] * method_mult(m, n), m, k });
  std::vector<Eigen::VectorXd> f(pts.size(), Eigen::VectorXd(M)), infl(pts.size(), Eigen::VectorXd(M)); Eigen::ArrayXd a(n), b(n), d2(n), e(n); const double k0 = 1 / (2 * M_PI); const double* first = wd.data();
  for (int k = 0; k < M; ++k) { a = wd.col(0) - wg(k, 0); b = wd.col(1) - wg(k, 1); d2 = -.5 * (a.square() + b.square());
    for (size_t p = 0; p < pts.size(); ++p) { const double s = pts[p].s, r = std::sqrt(s), reach = 8.7 * r; const int m = pts[p].m, lo = (int)(std::lower_bound(first, first + n, wg(k, 0) - reach) - first), len = (int)(std::upper_bound(first, first + n, wg(k, 0) + reach) - first) - lo;
      const double det = 1 / (s * q); auto E = e.segment(lo, len); E = (d2.segment(lo, len) / s).exp(); const double s0 = len ? E.sum() : 0; const double f0 = s0 * k0 * det / n; double v = f0, growth = 1; Eigen::Vector2d mu(0, 0); Eigen::Matrix2d S = Eigen::Matrix2d::Identity();
      if (m > 0) { auto A = a.segment(lo, len); auto B = b.segment(lo, len); mu << (E * A).sum() / s0, (E * B).sum() / s0;
        if (m == 2) { S(0, 0) = (E * (A - mu(0)).square()).sum() / s0; S(1, 1) = (E * (B - mu(1)).square()).sum() / s0; S(0, 1) = S(1, 0) = (E * (A - mu(0)) * (B - mu(1))).sum() / s0; S /= s; S.diagonal().array() += reg; }
        mu /= r; const double t = mu.dot(S.inverse() * mu); double c = std::exp(-.5 * t) / std::sqrt(S.determinant()); if (!std::isfinite(c)) c = 0; v *= c; growth = m == 1 ? 1 + mu.squaredNorm() : 2 + .5 * t * t; }
      f[p](k) = v; infl[p](k) = f0 == 0 ? std::numeric_limits<double>::infinity() : k0 * det / f0 * growth / n; } }
  const Eigen::VectorXd phi = tools_stats::dnorm(zg).rowwise().prod(); std::vector<std::vector<Loss>> out(3); for (int m = 0; m < 3; ++m) out[m].resize(fac[m].size());
  for (size_t p = 0; p < pts.size(); ++p) { Eigen::VectorXd c = f[p].cwiseQuotient(phi), i = infl[p].cwiseMin(1.3).cwiseMax(-.2); Eigen::MatrixXd v = Eigen::Map<Eigen::MatrixXd>(c.data(), G, G).transpose(), w = Eigen::Map<Eigen::MatrixXd>(i.data(), G, G).transpose(); v.array() += reg;
    tools_interpolation::InterpolationGrid I(gp, v), J(gp, w, 0); auto pdf = [&](const Eigen::MatrixXd& x) { Eigen::VectorXd y = I.interpolate(x); return Eigen::VectorXd(y.cwiseMax(1e-20)); };
    Loss& L = out[pts[p].m][pts[p].k]; L.l1 = (pdf(*T.g) - *T.cg).cwiseAbs().mean(); L.kl = T.t ? (T.lt->array() - pdf(*T.t).array().log()).mean() : 0; L.ll = pdf(u).array().log().sum(); L.npars = std::max(J.interpolate(u).sum(), 1.); }
  return out; }

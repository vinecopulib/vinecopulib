// candidates for the effective number of parameters of a tll fit, called at the end of TllBicop::fit() by vine/build.sh.
// TLLCOUNT in the environment: 0 as the library has it, 1 the share of each observation in its own fitted value,
// 2 the log-likelihood less the leave-one-out one, with the margins taken out, 3 as 1 with the margins taken out
#pragma once
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
namespace explore {
inline int count_mode() { static const int m = std::getenv("TLLCOUNT") ? std::atoi(std::getenv("TLLCOUNT")) : 0; return m; }
// zg: grid on the normal scale, gp: on the copula scale (ends at 0 and 1), x: data on the normal scale, u: where the density is evaluated
inline double count(int mode, const Eigen::VectorXd& zg, Eigen::VectorXd gp, const Eigen::MatrixXd& x, const Eigen::MatrixXd& u, const Eigen::Matrix2d& B, const std::string& method, const Eigen::VectorXd& weights) {
  const int G = (int)zg.size(), n = (int)x.rows(), me = method == "constant" ? 0 : method == "linear" ? 1 : 2; const double reg = 1.4901161193847656e-08; gp(0) = 0; gp(G - 1) = 1;
  const double b0 = std::sqrt(B(0, 0)), cor = B(0, 1) / B(0, 0), q = std::sqrt(1 - cor * cor); auto white = [&](double a, double b) { return Eigen::Array2d(a / b0, (b - cor * a) / q / b0); };
  Eigen::ArrayXXd wd(n, 2); wd.col(0) = x.col(0).array() / b0; wd.col(1) = (x.col(1).array() - cor * x.col(0).array()) / q / b0; const Eigen::ArrayXd w = weights.size() ? Eigen::ArrayXd(weights.array() / weights.mean()) : Eigen::ArrayXd(Eigen::ArrayXd::Ones(n));
  struct Node { double t, m1, m2, s11, s22, s12; }; std::vector<Node> N(G * G); Eigen::ArrayXd a(n), b(n), e(n);
  auto value = [&](const Node& o, int k) { double c = 1; if (me) { const double D = (o.s11 + reg * (me == 2)) * (o.s22 + reg * (me == 2)) - o.s12 * o.s12; c = std::exp(-.5 * ((o.s22 + reg * (me == 2)) * o.m1 * o.m1 - 2 * o.s12 * o.m1 * o.m2 + (o.s11 + reg * (me == 2)) * o.m2 * o.m2) / D) / std::sqrt(D); if (!std::isfinite(c)) c = 0; }
    return o.t * c / (2 * M_PI * b0 * b0 * q) / n * (2 * M_PI) * std::exp(.5 * (zg(k / G) * zg(k / G) + zg(k % G) * zg(k % G))); };
  for (int k = 0; k < G * G; ++k) { const Eigen::Array2d g = white(zg(k / G), zg(k % G)); a = wd.col(0) - g(0); b = wd.col(1) - g(1); e = w * (-.5 * (a.square() + b.square())).exp(); Node o{ e.sum(), 0, 0, 1, 1, 0 };
    if (me && o.t > 0) { o.m1 = (e * a).sum() / o.t; o.m2 = (e * b).sum() / o.t; if (me == 2) { a -= o.m1; b -= o.m2; o.s11 = (e * a * a).sum() / o.t; o.s22 = (e * b * b).sum() / o.t; o.s12 = (e * a * b).sum() / o.t; } } N[k] = o; }
  // the kernel estimate of each margin, relative to the normal density
  Eigen::MatrixXd mg = Eigen::MatrixXd::Zero(G, 2); for (int j = 0; j < 2; ++j) for (int r = 0; r < G; ++r) mg(r, j) = (w * (-.5 * ((x.col(j).array() - zg(r)) / b0).square()).exp()).sum();
  auto cell = [&](double v) { return std::min(std::max((int)(std::upper_bound(gp.data(), gp.data() + G, v) - gp.data()) - 1, 0), G - 2); };
  double total = 0, margins = 0; for (int i = 0; i < n; ++i) { if (w(i) == 0) continue; int c[2]; double h[2][2]; for (int j = 0; j < 2; ++j) { c[j] = cell(u(i, j)); const double t = (u(i, j) - gp(c[j])) / (gp(c[j] + 1) - gp(c[j])); h[j][0] = 1 - t; h[j][1] = t; }
    double full = 0, own = 0, rest = 0; for (int p = 0; p < 2; ++p) for (int l = 0; l < 2; ++l) { const int k = (c[0] + p) * G + c[1] + l; const Node& o = N[k]; const double f = h[0][p] * h[1][l], v = value(o, k); full += f * (v + reg); rest += f * reg; if (o.t == 0) continue;
        const Eigen::Array2d g = white(zg(c[0] + p), zg(c[1] + l)); const double A = wd(i, 0) - g(0), C = wd(i, 1) - g(1), s = w(i) * std::exp(-.5 * (A * A + C * C)) / o.t, X = A - o.m1, Y = C - o.m2;
        if (mode == 2) { const double r = 1 - s; if (r < 1e-12) continue; Node z{ o.t * r, 0, 0, 1, 1, 0 }; if (me) { z.m1 = (o.m1 - s * A) / r; z.m2 = (o.m2 - s * C) / r; } if (me == 2) { z.s11 = (o.s11 - s * X * X / r) / r; z.s22 = (o.s22 - s * Y * Y / r) / r; z.s12 = (o.s12 - s * X * Y / r) / r; } rest += f * value(z, k) * n / (n - w(i)); continue; }
        double d = 1; if (me) { const double s11 = o.s11 + reg * (me == 2), s22 = o.s22 + reg * (me == 2), D = s11 * s22 - o.s12 * o.s12, i11 = s22 / D, i22 = s11 / D, i12 = -o.s12 / D, P = i11 * o.m1 + i12 * o.m2, R = i12 * o.m1 + i22 * o.m2, pd = P * X + R * Y; d = 1 - pd; if (me == 2) d += .5 * (pd * pd - (P * o.m1 + R * o.m2) + reg * (P * P + R * R)) - .5 * (i11 * X * X + 2 * i12 * X * Y + i22 * Y * Y - 2 + reg * (i11 + i22)); }
        own += f * v * s * d; }
    total += mode == 2 ? std::log(full / rest) : own / full;
    for (int j = 0; j < 2; ++j) { double num = 0, den = 0; for (int p = 0; p < 2; ++p) { const double z = zg(c[j] + p), f = h[j][p] * std::exp(.5 * z * z), t = (x(i, j) - z) / b0; num += f * w(i) * std::exp(-.5 * t * t); den += f * mg(c[j] + p, j); } if (den > 0) margins += num / den; } }
  return std::max(1., mode == 1 ? total : total - margins + 1); }
}

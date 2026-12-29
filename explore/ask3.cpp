// X shapes (mixtures of two Gaussian copulas) and U shapes (Y = X^2 + noise): main, #823 and the new rule as whole libraries.
// ask THREADS OUTDIR. Writes fits.csv, and the densities of the first sample of n = 1000 for the figure.
#include "lib.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <numeric>
#include <random>
#include <thread>
using V = Eigen::VectorXd; using M = Eigen::MatrixXd;
static double Phi(double x) { return .5 * std::erfc(-x / std::sqrt(2.)); }
static double phi(double x) { return std::exp(-.5 * x * x) / std::sqrt(2 * M_PI); }
struct Shape { std::string name; std::function<void(std::mt19937_64&, double&, double&)> draw; // a pair on the scale of the model
  std::function<double(double, double)> logc; std::function<void(double, double, double&, double&)> to_u; std::function<double(double)> y_of_z, x_of_z; };
static Shape cross(double p, double r, double s) { char b[64]; snprintf(b, 64, "X p=%.1f r=%.2f/%.2f", p, r, s); Shape c; c.name = b;
  c.draw = [=](std::mt19937_64& g, double& x, double& y) { std::normal_distribution<> N; std::uniform_real_distribution<> U; const double q = U(g) < p ? r : s; x = N(g); y = q * x + std::sqrt(1 - q * q) * N(g); };
  auto f = [](double x, double y, double q) { return std::exp(-(x * x - 2 * q * x * y + y * y) / (2 * (1 - q * q)) + .5 * (x * x + y * y)) / std::sqrt(1 - q * q); };
  c.logc = [=](double x, double y) { return std::log(p * f(x, y, r) + (1 - p) * f(x, y, s)); };
  c.to_u = [](double x, double y, double& u, double& v) { u = Phi(x); v = Phi(y); }; c.x_of_z = c.y_of_z = [](double z) { return z; }; return c; }
static Shape parabola(bool normal, double sd) { char b[64]; snprintf(b, 64, "U %s X, sd=%.2f", normal ? "normal" : "uniform", sd); Shape c; c.name = b;
  auto xz = [=](double z) { return normal ? z : 2 * Phi(z) - 1; }; const int m = 4000; std::vector<double> q(m), w(m); double s = 0; for (int i = 0; i < m; ++i) { const double z = -8 + 16. * (i + .5) / m; q[i] = std::pow(xz(z), 2); s += w[i] = phi(z); } for (double& a : w) a /= s;
  auto cdf = [=](double y) { double t = 0; for (int i = 0; i < m; ++i) t += w[i] * Phi((y - q[i]) / sd); return t; }; auto pdf = [=](double y) { double t = 0; for (int i = 0; i < m; ++i) t += w[i] * phi((y - q[i]) / sd) / sd; return t; };
  c.draw = [=](std::mt19937_64& g, double& x, double& y) { std::normal_distribution<> N; x = xz(N(g)); y = x * x + sd * N(g); };
  c.logc = [=](double x, double y) { return -.5 * std::pow((y - x * x) / sd, 2) - .5 * std::log(2 * M_PI) - std::log(sd) - std::log(pdf(y)); };
  c.to_u = [=](double x, double y, double& u, double& v) { u = normal ? Phi(x) : .5 * (x + 1); v = cdf(y); }; c.x_of_z = xz;
  c.y_of_z = [=](double z) { double lo = -8 * sd, hi = 70; const double p = Phi(z); for (int k = 0; k < 80; ++k) { const double a = .5 * (lo + hi); (cdf(a) < p ? lo : hi) = a; } return .5 * (lo + hi); }; return c; }
static M pobs(const M& x) { const int n = (int)x.rows(); M u(n, 2); std::vector<int> o(n); for (int j = 0; j < 2; ++j) { std::iota(o.begin(), o.end(), 0); std::sort(o.begin(), o.end(), [&](int a, int b) { return x(a, j) < x(b, j); }); for (int i = 0; i < n; ++i) u(o[i], j) = (i + 1.) / (n + 1); } return u; }
int main(int, char** argv) {
  std::vector<Shape> S{ cross(.5, .5, -.5), cross(.5, .7, -.7), cross(.5, .9, -.9), cross(.5, .95, -.95), cross(.7, .9, -.9), cross(.5, .9, -.5), parabola(true, .25), parabola(true, .5), parabola(true, 1), parabola(true, 2), parabola(false, .1), parabola(false, .3) };
  const int G = 101; const double h = .08; M z(G * G, 2), g(G * G, 2); V base(G * G); for (int i = 0; i < G; ++i) for (int j = 0; j < G; ++j) { const int k = i * G + j; z.row(k) << -4 + h * i, -4 + h * j; g.row(k) << Phi(z(k, 0)), Phi(z(k, 1)); base(k) = phi(z(k, 0)) * phi(z(k, 1)); }
  const int T = 4000; std::vector<V> truth, lt; std::vector<M> test;
  for (auto& s : S) { V t(G * G); std::vector<double> y(G), x(G); for (int i = 0; i < G; ++i) { x[i] = s.x_of_z(-4 + h * i); y[i] = s.y_of_z(-4 + h * i); } for (int i = 0; i < G; ++i) for (int j = 0; j < G; ++j) t(i * G + j) = std::exp(s.logc(x[i], y[j])) * base(i * G + j); truth.push_back(t);
    std::mt19937_64 e(4711); M u(T, 2); V l(T); for (int i = 0; i < T; ++i) { double a, b; s.draw(e, a, b); s.to_u(a, b, u(i, 0), u(i, 1)); l(i) = s.logc(a, b); } test.push_back(u); lt.push_back(l); printf("%s: mass %.4f, mean log density %.4f\n", s.name.c_str(), t.sum() * h * h, l.mean()); }
  struct Job { int s, n, r; }; std::vector<Job> jobs; for (auto p : { std::pair<int, int>{ 10000, 12 }, { 1000, 60 }, { 200, 150 } }) for (int r = 0; r < p.second; ++r) for (int s = 0; s < (int)S.size(); ++s) jobs.push_back({ s, p.first, r });
  std::vector<std::string> out(jobs.size()); std::atomic<size_t> next{ 0 }; const std::string dir = argv[2];
  auto work = [&] { for (size_t k; (k = next++) < jobs.size();) { const Job J = jobs[k]; const Shape& s = S[J.s]; std::mt19937_64 e(1000003ull * J.r + J.n + 17); M x(J.n, 2); for (int i = 0; i < J.n; ++i) s.draw(e, x(i, 0), x(i, 1)); const M u = pobs(x);
      static const char* ME[] = { "constant", "linear", "quadratic" }; const bool dump = false; M D(G * G, 4); D.col(0) = truth[J.s];
      for (int me = 0; me < 3; ++me) for (int v = 1; v < 4; ++v) { const LibFit f = (v == 3 ? L_third::fit : v == 1 ? L_pr::fit : L_new::fit)(u, "cc", ME[me], V(), g, test[J.s]); const V d = f.g.cwiseProduct(base); if (dump && me == 0) D.col(v + 1) = d;
          char b[300]; snprintf(b, 300, "%s;%d;%d;%s;%d;%.7f;%.7f;%.5f;%.3f;%.5f\n", s.name.c_str(), J.n, J.r, ME[me], v, (d - truth[J.s]).cwiseAbs().sum() * h * h, (lt[J.s].array() - f.t.array().max(1e-20).log()).mean(), f.factor, f.npars, f.ll / J.n); out[k] += b; }
      if (dump) { FILE* p = fopen((dir + "/dens" + std::to_string(J.s) + ".txt").c_str(), "w"); for (int i = 0; i < G * G; ++i) fprintf(p, "%.5g %.5g %.5g %.5g\n", D(i, 0), D(i, 1), D(i, 2), D(i, 3)); fclose(p); p = fopen((dir + "/obs" + std::to_string(J.s) + ".txt").c_str(), "w"); for (int i = 0; i < J.n; ++i) fprintf(p, "%.6f %.6f\n", u(i, 0), u(i, 1)); fclose(p); } } };
  std::vector<std::thread> th; for (int i = 0; i < std::atoi(argv[1]); ++i) th.emplace_back(work); for (auto& t : th) t.join(); FILE* p = fopen((dir + "/fits3.csv").c_str(), "w"); for (auto& o : out) fputs(o.c_str(), p); fclose(p); }

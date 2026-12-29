// the effective number of parameters of a tll fit: candidates against the optimism.
// edf THREADS SET SEED n:reps... > csv
// optimism: n (mean in-sample - mean out-of-sample log-likelihood), with the true log density as a control variate.
#include "cop.hpp"
#include "held3.hpp"
#include "main_ace.hpp"
#include <atomic>
#include <cstdio>
#include <mutex>
#include <thread>
using namespace vinecopulib;
using V = Eigen::VectorXd; using M = Eigen::MatrixXd;
static const int G = 30;
struct Count { double npars, own, margins, exact, loo, loox, opt, in, out, l1, l2, opt2; };
// l1, l2: the log density less that of the fit without the observation, before and after the margins are normalized; opt2: optimism with test points ranked in the sample
// the fit of one method and bandwidth, and the counts
struct Fit {
  V gp, zg, w; M val, norm; double cor, q, s; int me, n; Eigen::ArrayXd f0, m1, m2, s11, s12, s22, f; Eigen::ArrayXXd wd, wg;
  Fit(const M& z, double c, double scale, int method) : cor(c), q(std::sqrt(1 - c * c)), s(scale), me(method), n((int)z.rows()) {
    gp = TllBicop().make_normal_grid(G); zg = tools_stats::qnorm(gp); wd.resize(n, 2); wd.col(0) = z.col(0).array(); wd.col(1) = (z.col(1).array() - cor * z.col(0).array()) / q; wd /= std::sqrt(s);
    wg.resize(G * G, 2); for (int a = 0; a < G; ++a) for (int b = 0; b < G; ++b) wg.row(a * G + b) << zg(a) / std::sqrt(s), (zg(b) - cor * zg(a)) / q / std::sqrt(s);
    f0.resize(G * G); m1 = m2 = s12 = Eigen::ArrayXd::Zero(G * G); s11 = s22 = Eigen::ArrayXd::Ones(G * G); f = f0; val.resize(G, G); const double det = 1 / (s * q); Eigen::ArrayXd a(n), b(n), e(n);
    for (int k = 0; k < G * G; ++k) { a = wd.col(0) - wg(k, 0); b = wd.col(1) - wg(k, 1); e = (-.5 * (a.square() + b.square())).exp(); const double t = e.sum(); f0(k) = t; double c0 = 1;
      if (me > 0 && t > 0) { m1(k) = (e * a).sum() / t; m2(k) = (e * b).sum() / t; if (me == 2) { a -= m1(k); b -= m2(k); s11(k) = (e * a * a).sum() / t + reg(); s22(k) = (e * b * b).sum() / t + reg(); s12(k) = (e * a * b).sum() / t; }
        const double D = s11(k) * s22(k) - s12(k) * s12(k); c0 = std::exp(-.5 * (s22(k) * m1(k) * m1(k) - 2 * s12(k) * m1(k) * m2(k) + s11(k) * m2(k) * m2(k)) / D) / std::sqrt(D); if (!std::isfinite(c0)) c0 = 0; }
      const double phi = std::exp(-.5 * (std::pow(zg(k / G), 2) + std::pow(zg(k % G), 2))) / (2 * M_PI); f(k) = t / (2 * M_PI) * det / n * c0 / phi; val(k / G, k % G) = f(k) + reg(); } }
  static double reg() { return TllBicop::regularization(); }
  // derivative of log f at node k with respect to the log weight of observation i
  double lever(int k, int i) const { if (f0(k) == 0) return 0; const double a = wd(i, 0) - wg(k, 0), b = wd(i, 1) - wg(k, 1), h = std::exp(-.5 * (a * a + b * b)) / f0(k); if (me == 0) return h; const double x = a - m1(k), y = b - m2(k);
    const double D = s11(k) * s22(k) - s12(k) * s12(k), i11 = s22(k) / D, i22 = s11(k) / D, i12 = -s12(k) / D, p = i11 * m1(k) + i12 * m2(k), r = i12 * m1(k) + i22 * m2(k); if (me == 1) return h * (1 - (p * x + r * y));
    const double pd = p * x + r * y, t = p * m1(k) + r * m2(k), rr = reg() * (p * p + r * r); // S without the regularization changes with the weights
    return h * (1 - pd + .5 * (pd * pd - (t - rr)) - .5 * (i11 * x * x + 2 * i12 * x * y + i22 * y * y - (2 - reg() * (i11 + i22)))); } };
// the value at node k without observation i
static double without(const Fit& F, int k, int i) { const double t = F.f0(k); if (t == 0) return Fit::reg(); const double a = F.wd(i, 0) - F.wg(k, 0), b = F.wd(i, 1) - F.wg(k, 1), h = std::exp(-.5 * (a * a + b * b)) / t, l = 1 - h; if (l < 1e-12) return Fit::reg(); const double n = F.n; double c0 = 1;
  if (F.me > 0) { const double m1 = (F.m1(k) - h * a) / l, m2 = (F.m2(k) - h * b) / l; double s11 = 1, s22 = 1, s12 = 0;
    if (F.me == 2) { const double x = a - F.m1(k), y = b - F.m2(k); s11 = (F.s11(k) - Fit::reg() - h * x * x / l) / l + Fit::reg(); s22 = (F.s22(k) - Fit::reg() - h * y * y / l) / l + Fit::reg(); s12 = (F.s12(k) - h * x * y / l) / l; }
    const double D = s11 * s22 - s12 * s12; c0 = std::exp(-.5 * (s22 * m1 * m1 - 2 * s12 * m1 * m2 + s11 * m2 * m2) / D) / std::sqrt(D); if (!std::isfinite(c0)) c0 = 0; }
  const double phi = std::exp(-.5 * (std::pow(F.zg(k / G), 2) + std::pow(F.zg(k % G), 2))) / (2 * M_PI); return t * l / (2 * M_PI) / (F.s * F.q) / (n - 1) * c0 / phi + Fit::reg(); }
int main(int argc, char** argv) {
  const auto cops = cops_of(argv[2]); const uint64_t seed = std::atoll(argv[3]); struct Job { int c, n, r; }; std::vector<Job> jobs;
  for (int a = 4; a < argc; ++a) { int n, R; sscanf(argv[a], "%d:%d", &n, &R); for (int r = 0; r < R; ++r) for (int c = 0; c < (int)cops.size(); ++c) jobs.push_back({ c, n, r }); }
  std::sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.n != b.n ? a.n > b.n : a.r < b.r; }); std::atomic<size_t> next{ 0 }; std::mutex mu;
  auto work = [&] { for (size_t j; (j = next++) < jobs.size();) { const Job J = jobs[j]; const Cop& c = cops[J.c]; const int n = J.n; const uint64_t sd = seed + 7000003ull * n + 31 * J.r + 11; const M x = c.sim(n, sd), u = tools_stats::to_pseudo_obs(x), z = tools_stats::qnorm(u), t = c.sim(20000, sd + 555);
      const Eigen::ArrayXd lx = c.pdf(x).array().log(), lt = c.pdf(t).array().log(); const double cor = std::min(std::max(wdm::wdm(z, "cor")(0, 1), -.95), .95), R = std::max(1., tools_stats::relative_curvature(z, cor, V::Constant(n, 1. / n), 1. / n));
      const double mc = main_ace::pairwise_mcor(z, V()); double fm = std::pow(std::fabs(cor / mc), .5 * mc); if (!std::isfinite(fm)) fm = 1; const std::vector<std::pair<const char*, double>> rules{ { "main", std::max(fm, 1e-3) }, { "p4", 1.15 * std::pow(R, -.4) }, { "p3", 1.15 * std::pow(R, -1. / 3) }, { "one", 1 }, { "quarter", .25 } };
      M tr(t.rows(), 2); for (int k = 0; k < 2; ++k) { std::vector<double> q(x.col(k).data(), x.col(k).data() + n); std::sort(q.begin(), q.end()); for (int i = 0; i < t.rows(); ++i) tr(i, k) = (std::lower_bound(q.begin(), q.end(), t(i, k)) - q.begin() + .5) / (n + 1.); }
      std::string o; char b[400];
      for (int me = 0; me < 3; ++me) for (auto& ru : rules) { const double mult = me == 0 ? std::pow(n, -1. / 3) : 1.5 * std::pow(n, me == 1 ? -1. / 3 : -1. / 5); const Fit F(z, cor, mult * ru.second, me); tools_interpolation::InterpolationGrid I(F.gp, F.val); const M N = I.get_values(); const V w = I.weights_; Count C{};
          // the library's count
          { M infl(G, G); const double tot = 1; for (int k = 0; k < G * G; ++k) { const double D = F.s11(k) * F.s22(k) - F.s12(k) * F.s12(k), tt = (F.s22(k) * F.m1(k) * F.m1(k) - 2 * F.s12(k) * F.m1(k) * F.m2(k) + F.s11(k) * F.m2(k) * F.m2(k)) / D; const double g = me == 0 ? 1 : me == 1 ? 1 + tt : 2 + .5 * tt * tt; infl(k / G, k % G) = F.f0(k) == 0 ? 1.3 : std::min(1.3, tot / F.f0(k) * g); } C.npars = std::max(1., tools_interpolation::InterpolationGrid(F.gp, infl, 0).interpolate(u).sum()); }
          // the linear system of the margins: a_r + sum_c P_rc b_c = -rho_r, b_c + sum_r Q_rc a_r = -gamma_c
          const M P = N * w.asDiagonal(), Q = w.asDiagonal() * N; M A = M::Identity(2 * G, 2 * G); A.topRightCorner(G, G) = P; A.bottomLeftCorner(G, G) = Q.transpose(); const M inv = A.completeOrthogonalDecomposition().pseudoInverse();
          const M share = (F.val.array() - Fit::reg()) / F.val.array(); // of the estimate in the value at a node
          const V mr = F.val * w, mc_ = F.val.transpose() * w; M e(G, G); V rhs(2 * G);
          const int step = std::max(1, n / 200); for (int i = 0; i < n; ++i) { const int r0 = (int)I.find_cell(u(i, 0)), c0 = (int)I.find_cell(u(i, 1)); const double tr = (u(i, 0) - I.grid_points_(r0)) / (I.grid_points_(r0 + 1) - I.grid_points_(r0)), tc = (u(i, 1) - I.grid_points_(c0)) / (I.grid_points_(c0 + 1) - I.grid_points_(c0));
            for (int r = 0; r < G; ++r) for (int k = 0; k < G; ++k) e(r, k) = F.lever(r * G + k, i) * share(r, k);
            const double br[2] = { 1 - tr, tr }, bc[2] = { 1 - tc, tc }; double num = 0, den = 0, dn = 0;
            rhs.head(G) = -(P.cwiseProduct(e)).rowwise().sum(); rhs.tail(G) = -(Q.cwiseProduct(e)).colwise().sum().transpose(); const V ab = inv * rhs; double xn = 0;
            for (int p = 0; p < 2; ++p) for (int l = 0; l < 2; ++l) { const int r = r0 + p, k = c0 + l; const double g = br[p] * bc[l]; num += g * F.val(r, k) * e(r, k); den += g * F.val(r, k); dn += g * N(r, k); xn += g * N(r, k) * (e(r, k) + ab(r) + ab(G + k)); }
            const double own = num / den, ex = xn / dn; C.own += own; C.exact += ex; C.loo += -std::log(std::max(1e-3, 1 - own)); C.loox += -std::log(std::max(1e-3, 1 - ex));
            if (i % step == (int)(J.r % step)) { M v(G, G); for (int k = 0; k < G * G; ++k) v(k / G, k % G) = without(F, k, i); const tools_interpolation::InterpolationGrid L(F.gp, v); double r1 = 0, r2 = 0; for (int p = 0; p < 2; ++p) for (int l = 0; l < 2; ++l) { r1 += br[p] * bc[l] * v(r0 + p, c0 + l); r2 += br[p] * bc[l] * L.values_(r0 + p, c0 + l); }
              C.l1 += step * std::log(den / std::max(r1, 1e-20)); C.l2 += step * std::log(dn / std::max(r2, 1e-20)); }
            // each margin on its own
            double a1 = 0, d1 = 0, a2 = 0, d2 = 0; for (int p = 0; p < 2; ++p) { a1 += br[p] * F.val.row(r0 + p).cwiseProduct(e.row(r0 + p)).dot(w); d1 += br[p] * mr(r0 + p); a2 += bc[p] * F.val.col(c0 + p).cwiseProduct(e.col(c0 + p)).dot(w); d2 += bc[p] * mc_(c0 + p); } C.margins += a1 / d1 + a2 / d2; }
          const Eigen::ArrayXd in = I.interpolate(u).array().max(1e-20).log(), ou = I.interpolate(t).array().max(1e-20).log(); C.opt = (in - lx).sum() - n * (ou - lt).mean(); C.in = in.mean(); C.opt2 = (in - lx).sum() - n * (I.interpolate(tr).array().max(1e-20).log() - lt).mean(); C.out = (lt - ou).mean();
          snprintf(b, 400, "%s;%d;%d;%d;%s;%.4f;%.3f;%.3f;%.3f;%.3f;%.3f;%.3f;%.3f;%.5f;%.5f;%.3f;%.3f;%.3f\n", c.name.c_str(), n, J.r, me, ru.first, ru.second, C.npars, C.own, C.margins, C.exact, C.loo, C.loox, C.opt, C.in, C.out, C.l1, C.l2, C.opt2); o += b; }
      std::lock_guard<std::mutex> l(mu); fputs(o.c_str(), stdout); fflush(stdout); } };
  std::vector<std::thread> th; for (int i = 0; i < std::atoi(argv[1]); ++i) th.emplace_back(work); for (auto& t : th) t.join(); }

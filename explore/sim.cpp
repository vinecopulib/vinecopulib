// loss curves over the bandwidth factor and the statistics a rule may use, one record of doubles per sample.
// sim THREADS OUT SET SEED n:reps...   (SET: known | held). Starts no sample after 480 s and writes those it has.
// With FEAT in the environment: the statistics only, no fits.
#include "cop.hpp"
#include "held.hpp"
#include "curve.hpp"
#include "main_ace.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <thread>
static const std::vector<double> FAC = { .02, .03, .045, .067, .1, .14, .19, .25, .32, .4, .5, .6, .7, .8, .9, 1, 1.12, 1.27, 1.5, 1.85, 2.4, 3.2 };
static const int KC = 12, KH = 4;
int main(int argc, char** argv) {
  const int nt = std::atoi(argv[1]); const std::string set = argv[3]; const uint64_t seed = std::atoll(argv[4]); auto cops = set == "held" ? held_cops() : all_cops();
  const int m = 64; Eigen::MatrixXd g(m * m, 2); for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) g.row(i * m + j) << (i + .5) / m, (j + .5) / m;
  std::vector<Eigen::MatrixXd> test; std::vector<Eigen::VectorXd> lt, cg; for (auto& c : cops) { auto x = c.sim(5000, 987654321 + seed); test.push_back(x); lt.push_back(c.pdf(x).array().log()); cg.push_back(c.pdf(g)); }
  if (set == "held") for (size_t c = 0; c < cops.size(); ++c) { const Eigen::Map<const Eigen::MatrixXd> P(cg[c].data(), m, m); printf("%s mass %.4f margins %.3f %.3f\n", cops[c].name.c_str(), P.mean(), (P.rowwise().mean().array() - 1).abs().maxCoeff(), (P.colwise().mean().array() - 1).abs().maxCoeff()); }
  struct Job { int c, n, r; }; std::vector<Job> jobs; for (int a = 5; a < argc; ++a) { int n, R; sscanf(argv[a], "%d:%d", &n, &R); for (int r = 0; r < R; ++r) for (int c = 0; c < (int)cops.size(); ++c) jobs.push_back({ c, n, r }); }
  std::sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.n != b.n ? a.n > b.n : a.r < b.r; });
  // record: copula, n, rep, cor, main's mcor, KC x KC cosine covariances, KH x KH Hermite means, then per method: FAC and main's factor, 4 losses each
  const bool feat = std::getenv("FEAT"); const int nf = feat ? 0 : (int)FAC.size() + 1, len = 5 + KC * KC + KH * KH + 3 * nf * 4; std::vector<double> out((size_t)len * jobs.size()); std::atomic<size_t> next{ 0 };
  const auto t0 = std::chrono::steady_clock::now(); auto late = [&] { return std::chrono::steady_clock::now() - t0 > std::chrono::seconds(480); }; std::vector<char> ran(jobs.size(), 0);
  auto work = [&] { for (size_t j; !late() && (j = next++) < jobs.size();) { ran[j] = 1; auto J = jobs[j]; auto& c = cops[J.c]; const Eigen::MatrixXd u = tools_stats::to_pseudo_obs(c.sim(J.n, seed + 7000003ull * J.n + 31 * J.r + 11)), z = tools_stats::qnorm(u); const double n = J.n;
      const double cor = wdm::wdm(z, "cor")(0, 1), cc = std::min(std::max(cor, -.95), .95), old = main_ace::pairwise_mcor(z, Eigen::VectorXd()); double fm = std::pow(std::fabs(cc / old), .5 * old); if (!std::isfinite(fm)) fm = 1; fm = std::max(fm, 1e-4);
      double* r = &out[j * len]; *r++ = J.c; *r++ = J.n; *r++ = J.r; *r++ = cor; *r++ = old;
      const Eigen::ArrayXXd v = (u.array() * (n + 1) - .5) / n; Eigen::ArrayXXd A(J.n, KC), B(J.n, KC); for (int k = 0; k < KC; ++k) { A.col(k) = (M_PI * (k + 1) * v.col(0)).cos(); B.col(k) = (M_PI * (k + 1) * v.col(1)).cos(); A.col(k) -= A.col(k).mean(); B.col(k) -= B.col(k).mean(); }
      const Eigen::MatrixXd C = A.matrix().transpose() * B.matrix() / n; for (int a = 0; a < KC; ++a) for (int b = 0; b < KC; ++b) *r++ = C(a, b);
      auto he = [&](int k, const Eigen::ArrayXd& x) -> Eigen::ArrayXd { return k == 1 ? x : k == 2 ? Eigen::ArrayXd((x.square() - 1) / std::sqrt(2.)) : k == 3 ? Eigen::ArrayXd((x.cube() - 3 * x) / std::sqrt(6.)) : Eigen::ArrayXd((x.square().square() - 6 * x.square() + 3) / std::sqrt(24.)); };
      for (int a = 1; a <= KH; ++a) for (int b = 1; b <= KH; ++b) *r++ = (he(a, z.col(0).array()) * he(b, z.col(1).array())).mean();
      if (feat) continue;
      std::vector<double> f = FAC; f.push_back(fm); const Target T{ &g, &test[J.c], &cg[J.c], &lt[J.c] }; const auto L = curves(u, cor, { f, f, f }, T);
      if (J.r == 0 && J.n <= 1000) for (int me = 0; me < 3; ++me) { FitControlsBicop co({ BicopFamily::tll }); co.set_nonparametric_method(method_name(me)); Bicop b(BicopFamily::tll); b.fit(u, co); // the library's own fit, against the factor of its rule
          const double fl = TllBicop().select_bandwidth(u, z, "constant", Eigen::VectorXd())(0, 0) / method_mult(0, n); const auto K = curves(u, cor, { { fl }, { fl }, { fl } }, T);
          const double e = std::max(std::fabs((b.pdf(g) - cg[J.c]).cwiseAbs().mean() - K[me][0].l1), std::max(std::fabs(b.get_loglik() - K[me][0].ll) / n, std::fabs(b.get_npars() - K[me][0].npars) / n)); if (!(e < 1e-9)) fprintf(stderr, "MISMATCH %s %d %d %g\n", c.name.c_str(), J.n, me, e); }
      for (int me = 0; me < 3; ++me) for (auto& l : L[me]) { *r++ = l.l1; *r++ = l.kl; *r++ = l.ll; *r++ = l.npars; } } };
  std::vector<std::thread> th; for (int i = 0; i < nt; ++i) th.emplace_back(work); for (auto& t : th) t.join();
  FILE* fp = fopen((std::string(argv[2]) + ".bin").c_str(), "wb"); size_t kept = 0; for (size_t j = 0; j < jobs.size(); ++j) if (ran[j]) { fwrite(&out[j * len], 8, len, fp); ++kept; } fclose(fp);
  fp = fopen((std::string(argv[2]) + ".txt").c_str(), "w"); fprintf(fp, "%d %d %d %d\n", len, KC, KH, nf); for (double x : FAC) fprintf(fp, "%g ", x); fprintf(fp, "\n"); for (auto& c : cops) fprintf(fp, "%s;%.6f\n", c.name.c_str(), c.truth); fclose(fp);
  printf("%zu records of %d, %zu asked\n", kept, len, jobs.size()); }

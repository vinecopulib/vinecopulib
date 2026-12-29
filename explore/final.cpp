// main, #823 and the working tree as whole libraries on a set of copulas: final THREADS SET SEED n:reps...
// columns: copula number; copula; n; replicate; method; version (0 main, 1 #823, 2 new); L1; loss of log-likelihood; factor; npars; optimism
#include "held4.hpp"
#include "lib.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <mutex>
#include <thread>
using namespace vinecopulib;
int main(int argc, char** argv) {
  const auto cops = cops_named(argv[2]); const uint64_t seed = std::atoll(argv[3]); const int m = 64; Eigen::MatrixXd g(m * m, 2); for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) g.row(i * m + j) << (i + .5) / m, (j + .5) / m;
  std::vector<Eigen::MatrixXd> test; std::vector<Eigen::VectorXd> lt, cg; for (auto& c : cops) { const Eigen::MatrixXd x = c.sim(10000, 987654321 + seed); test.push_back(x); lt.push_back(c.pdf(x).array().log()); cg.push_back(c.pdf(g)); const Eigen::Map<const Eigen::MatrixXd> P(cg.back().data(), m, m); fprintf(stderr, "%s mass %.4f margins %.3f %.3f\n", c.name.c_str(), P.mean(), (P.rowwise().mean().array() - 1).abs().maxCoeff(), (P.colwise().mean().array() - 1).abs().maxCoeff()); }
  struct Job { int c, n, r; }; std::vector<Job> jobs; for (int a = 4; a < argc; ++a) { int n, R; sscanf(argv[a], "%d:%d", &n, &R); for (int r = 0; r < R; ++r) for (int c = 0; c < (int)cops.size(); ++c) jobs.push_back({ c, n, r }); }
  std::atomic<size_t> next{ 0 }; std::mutex mu; const auto t0 = std::chrono::steady_clock::now();
  auto work = [&] { for (size_t j; std::chrono::steady_clock::now() - t0 < std::chrono::seconds(420) && (j = next++) < jobs.size();) { const Job J = jobs[j]; const Eigen::MatrixXd x = cops[J.c].sim(J.n, seed + 7000003ull * J.n + 31 * J.r + 11), u = tools_stats::to_pseudo_obs(x); const double lx = cops[J.c].pdf(x).array().log().sum(); std::string o; char b[300];
      for (const char* me : { "constant", "linear", "quadratic" }) for (int v = 0; v < 3; ++v) { const LibFit F = (v == 0 ? L_main::fit : v == 1 ? L_pr::fit : L_new::fit)(u, "cc", me, Eigen::VectorXd(), g, test[J.c]); const double kl = (lt[J.c].array() - F.t.array().max(1e-20).log()).mean();
          snprintf(b, 300, "%d;%s;%d;%d;%s;%d;%.7f;%.7f;%.5f;%.3f;%.3f\n", J.c, cops[J.c].name.c_str(), J.n, J.r, me, v, (F.g - cg[J.c]).cwiseAbs().mean(), kl, F.factor, F.npars, F.ll - lx + J.n * kl); o += b; }
      std::lock_guard<std::mutex> l(mu); fputs(o.c_str(), stdout); } };
  std::vector<std::thread> th; for (int i = 0; i < std::atoi(argv[1]); ++i) th.emplace_back(work); for (auto& t : th) t.join(); fprintf(stderr, "%zu of %zu\n", std::min(next.load(), jobs.size()), jobs.size()); }

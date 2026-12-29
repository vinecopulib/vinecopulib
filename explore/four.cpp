// the characteristic function of the whitened normal scores at integer frequencies, for the samples of sim.cpp (same seeds). TOP: the bound of the correlation, 0.95 by default.
// four THREADS OUT SET SEED n:reps...   record: copula, n, rep, cor, then for q = 0 .. W^2 the sum of |phi(j, k)|^2 over the integers j, k with j^2 + k^2 = q
#include "cop.hpp"
#include "held3.hpp"
#include <atomic>
#include <cstdio>
#include <thread>
using namespace vinecopulib;
static const int W = 14;
int main(int argc, char** argv) {
  const double top = std::getenv("TOP") ? std::atof(std::getenv("TOP")) : .95; const std::string set = argv[3]; const uint64_t seed = std::atoll(argv[4]); auto cops = cops_of(set);
  struct Job { int c, n, r; }; std::vector<Job> jobs; for (int a = 5; a < argc; ++a) { int n, R; sscanf(argv[a], "%d:%d", &n, &R); for (int r = 0; r < R; ++r) for (int c = 0; c < (int)cops.size(); ++c) jobs.push_back({ c, n, r }); }
  std::sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.n != b.n ? a.n > b.n : a.r < b.r; });
  const int len = 5 + W * W; std::vector<double> out((size_t)len * jobs.size()); std::atomic<size_t> next{ 0 };
  auto work = [&] { for (size_t j; (j = next++) < jobs.size();) { auto J = jobs[j]; const Eigen::MatrixXd z = tools_stats::qnorm(tools_stats::to_pseudo_obs(cops[J.c].sim(J.n, seed + 7000003ull * J.n + 31 * J.r + 11))); const double cor = wdm::wdm(z, "cor")(0, 1), c = std::min(std::max(cor, -top), top);
      auto wave = [&](const Eigen::ArrayXd& x) { Eigen::ArrayXXd p(x.size(), 2 * W + 1); for (int k = 0; k <= W; ++k) { p.col(k) = (k * x).cos() * (k ? std::sqrt(2.) : 1.); if (k) p.col(W + k) = (k * x).sin() * std::sqrt(2.); } return p; };
      const Eigen::ArrayXd x = z.col(0), y = z.col(1); const Eigen::ArrayXXd P = wave((x + y) / std::sqrt(2 * (1 + c))), Q = wave((x - y) / std::sqrt(2 * (1 - c)));
      double* r = &out[j * len]; *r++ = J.c; *r++ = J.n; *r++ = J.r; *r++ = cor; const Eigen::MatrixXd M = P.matrix().transpose() * Q.matrix() / J.n;
      for (int a = 0; a <= 2 * W; ++a) for (int b = 0; b <= 2 * W; ++b) { const int f = a > W ? a - W : a, g = b > W ? b - W : b; if (f * f + g * g <= W * W) r[f * f + g * g] += M(a, b) * M(a, b); } } };
  std::vector<std::thread> th; for (int i = 0; i < std::atoi(argv[1]); ++i) th.emplace_back(work); for (auto& t : th) t.join();
  FILE* f = fopen(argv[2], "wb"); fwrite(out.data(), 8, out.size(), f); fclose(f); printf("%zu records of %d\n", jobs.size(), len); }

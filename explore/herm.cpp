// statistics of the whitened normal scores in Hermite functions, for the samples of sim.cpp (same seeds and order).
// herm THREADS OUT SET SEED n:reps...   record: copula, n, rep, cor, K x K means M_jk of psi_j(s) psi_k(d), K x K means of their squares, and per size k the mean of |Laplacian psi_j psi_k|^2 summed over j, k < k
#include "cop.hpp"
#include "held3.hpp"
#include <atomic>
#include <cstdio>
#include <thread>
using namespace vinecopulib;
static const int K = 14;
int main(int argc, char** argv) {
  const std::string set = argv[3]; const uint64_t seed = std::atoll(argv[4]); auto cops = cops_of(set);
  struct Job { int c, n, r; }; std::vector<Job> jobs; for (int a = 5; a < argc; ++a) { int n, R; sscanf(argv[a], "%d:%d", &n, &R); for (int r = 0; r < R; ++r) for (int c = 0; c < (int)cops.size(); ++c) jobs.push_back({ c, n, r }); }
  std::sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.n != b.n ? a.n > b.n : a.r < b.r; });
  const int len = 4 + 2 * K * K + K; std::vector<double> out((size_t)len * jobs.size()); std::atomic<size_t> next{ 0 };
  auto work = [&] { for (size_t j; (j = next++) < jobs.size();) { auto J = jobs[j]; const Eigen::MatrixXd z = tools_stats::qnorm(tools_stats::to_pseudo_obs(cops[J.c].sim(J.n, seed + 7000003ull * J.n + 31 * J.r + 11))); const double cor = wdm::wdm(z, "cor")(0, 1), c = std::min(std::max(cor, -.95), .95);
      auto psi = [&](const Eigen::ArrayXd& x) { Eigen::ArrayXXd p(x.size(), K + 2); p.col(0) = std::pow(M_PI, -.25) * (-x.square() / 2).exp(); p.col(1) = std::sqrt(2.) * x * p.col(0); for (int k = 1; k <= K; ++k) p.col(k + 1) = std::sqrt(2. / (k + 1)) * x * p.col(k) - std::sqrt(k / (k + 1.)) * p.col(k - 1); return p; };
      const Eigen::ArrayXd x = z.col(0), y = z.col(1), s = (x + y) / std::sqrt(2 * (1 + c)), d = (x - y) / std::sqrt(2 * (1 - c)); const Eigen::ArrayXXd P = psi(s), Q = psi(d);
      double* r = &out[j * len]; *r++ = J.c; *r++ = J.n; *r++ = J.r; *r++ = cor;
      const Eigen::MatrixXd M = P.matrix().leftCols(K).transpose() * Q.matrix().leftCols(K) / J.n, D = P.square().matrix().leftCols(K).transpose() * Q.square().matrix().leftCols(K) / J.n;
      for (int a = 0; a < K; ++a) for (int b = 0; b < K; ++b) *r++ = M(a, b); for (int a = 0; a < K; ++a) for (int b = 0; b < K; ++b) *r++ = D(a, b);
      // psi_k'' = (x^2 - 2 k - 1) psi_k
      Eigen::ArrayXd a2 = Eigen::ArrayXd::Zero(J.n), b2 = a2, ax = a2, bx = a2, a0 = a2, b0 = a2; for (int k = 0; k < K; ++k) { const Eigen::ArrayXd u = (s.square() - 2 * k - 1) * P.col(k), v = (d.square() - 2 * k - 1) * Q.col(k); a2 += u.square(); b2 += v.square(); ax += u * P.col(k); bx += v * Q.col(k); a0 += P.col(k).square(); b0 += Q.col(k).square(); *r++ = (a2 * b0 + a0 * b2 + 2 * ax * bx).mean(); } } };
  std::vector<std::thread> th; for (int i = 0; i < std::atoi(argv[1]); ++i) th.emplace_back(work); for (auto& t : th) t.join();
  FILE* f = fopen(argv[2], "wb"); fwrite(out.data(), 8, out.size(), f); fclose(f); printf("%zu records of %d\n", jobs.size(), len); }

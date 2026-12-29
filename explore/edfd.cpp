// the number of parameters against the optimism for discrete variables, weights and repeated rows; edfd THREADS n:reps...
// columns: case; copula; n; method; version (main, #823, old, new); npars; optimism
#define main cmp_main
#include "cmp.cpp"
#undef main
#include <mutex>
int main(int argc, char** argv) { const auto cops = pick(); Eigen::MatrixXd g(m * m, 2); for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) g.row(i * m + j) << (i + .5) / m, (j + .5) / m;
  auto eq = [](int k) { std::vector<double> b; for (int i = 1; i < k; ++i) b.push_back(std::round(64. * i / k) / 64); return b; }; const std::vector<double> c, skew = { 24 / 64., 40 / 64., 50 / 64., 57 / 64., 61 / 64. };
  const std::vector<Case> K = { { "cont,cont", "cc", c, c, 0 }, { "binary,cont", "dc", eq(2), c, 0 }, { "binary,binary", "dd", eq(2), eq(2), 0 }, { "4,4", "dd", eq(4), eq(4), 0 }, { "count,cont", "dc", skew, c, 0 }, { "count,count", "dd", skew, skew, 0 }, { "10,10", "dd", eq(10), eq(10), 0 }, { "exp weights", "cc", c, c, 1 } };
  struct Job { int k, c, n, r; }; std::vector<Job> jobs; for (int a = 2; a < argc; ++a) { int n, R; sscanf(argv[a], "%d:%d", &n, &R); for (int r = 0; r < R; ++r) for (int k = 0; k < (int)K.size(); ++k) for (int q = 0; q < (int)cops.size(); ++q) jobs.push_back({ k, q, n, r }); }
  std::atomic<size_t> next{ 0 }; std::mutex mu; const auto t0 = std::chrono::steady_clock::now();
  auto work = [&] { for (size_t j; std::chrono::steady_clock::now() - t0 < std::chrono::seconds(400) && (j = next++) < jobs.size();) { const Job J = jobs[j]; const Case& C = K[J.k]; const uint64_t s = 777000111ull + 7000003ull * J.n + 31 * J.r; const Eigen::MatrixXd x = cops[J.c].sim(J.n, s), y = cops[J.c].sim(8000, s + 9), P = cells(cops[J.c].pdf(g), C);
      auto truth = [&](const Eigen::MatrixXd& v) { double t = 0; for (int i = 0; i < v.rows(); ++i) t += std::log(std::max(1e-3, P(std::min(m - 1, (int)(v(i, 0) * m)), std::min(m - 1, (int)(v(i, 1) * m))))); return t / v.rows(); }; // any function will do as a control variate
      auto known = [&](const Eigen::MatrixXd& v) { if (C.types == "cc") return v; Eigen::MatrixXd u(v.rows(), 4); for (int d = 0; d < 2; ++d) { const auto& b = d ? C.b2 : C.b1; for (int i = 0; i < v.rows(); ++i) { if (b.empty()) { u(i, d) = u(i, d + 2) = v(i, d); continue; } const int k = (int)(std::upper_bound(b.begin(), b.end(), v(i, d)) - b.begin()); u(i, d) = k < (int)b.size() ? b[k] : 1; u(i, d + 2) = k ? b[k - 1] : 0; } } return u; };
      Eigen::VectorXd w; if (C.weights == 1) { RNG e(s + 5); std::uniform_real_distribution<> U; w.resize(J.n); for (int i = 0; i < J.n; ++i) w(i) = -std::log(U(e)); }
      const Eigen::MatrixXd u = C.types == "cc" ? tools_stats::to_pseudo_obs(x, "average", w) : ranks4(x, C), t = known(y); const double d0 = truth(x) - truth(y); std::string o; char b[300];
      for (int me = 0; me < 3; ++me) for (int v = 0; v < NV; ++v) { static const char* MN[] = { "constant", "linear", "quadratic" }; const LibFit F = FIT[v](u, C.types, MN[me], w, Eigen::MatrixXd(), t); const double opt = J.n * (F.ll / J.n - F.t.array().max(1e-20).log().mean() - d0); snprintf(b, 300, "%s;%s;%d;%s;%s;%.4f;%.4f\n", C.name.c_str(), cops[J.c].name.c_str(), J.n, MN[me], NM[v], F.npars, opt); o += b; }
      std::lock_guard<std::mutex> l(mu); fputs(o.c_str(), stdout); } };
  std::vector<std::thread> th; for (int i = 0; i < std::atoi(argv[1]); ++i) th.emplace_back(work); for (auto& q : th) q.join(); }

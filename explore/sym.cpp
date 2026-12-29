// small checks: pairwise_mcor() under exchange of the columns, weights against repeated rows, a single weight
#include <iostream>
#include <random>
#include <vinecopulib.hpp>
using namespace vinecopulib;
using M = Eigen::MatrixXd; using V = Eigen::VectorXd;
static double factor(const M& o, const V& w) { const M z = tools_stats::qnorm(tools_stats::pair_soft_pseudo_obs(o, w, 0.)); return TllBicop().select_bandwidth(z, "constant", w, o)(0, 0) * std::pow((double)o.rows(), 1. / 3); }
int main() {
  std::mt19937_64 g(3); std::uniform_real_distribution<> U; double a = 0;
  for (int it = 0; it < 3000; ++it) { const int n = 2 + it % 300; M x(n, 2), y(n, 2); V w; if (it % 2) { w.resize(n); for (int i = 0; i < n; ++i) w(i) = U(g); }
    for (int i = 0; i < n; ++i) { x(i, 0) = U(g); x(i, 1) = it % 3 ? U(g) * x(i, 0) : std::floor(4 * U(g)); } y << x.col(1), x.col(0);
    const double p = tools_stats::pairwise_mcor(x, w), q = tools_stats::pairwise_mcor(y, w); if (p != q && !(std::isnan(p) && std::isnan(q))) a = std::max(a, std::fabs(p - q)); }
  std::cout << "largest change of pairwise_mcor() by swapping the columns " << a << "\n";
  for (int n : { 200, 1000, 5000 }) for (int it = 0; it < 3; ++it) { M u(n, 2);
    if (it == 0) u = Bicop(BicopFamily::gaussian, 0, V::Constant(1, .5)).simulate(n, false, { 5 }); if (it == 1) u = Bicop(BicopFamily::clayton, 0, V::Constant(1, 4.)).simulate(n, false, { 6 });
    if (it == 2) for (int i = 0; i < n; ++i) { u(i, 0) = U(g); u(i, 1) = std::pow(2 * u(i, 0) - 1, 2) + .3 * U(g); }
    V w(n); std::vector<int> k; for (int i = 0; i < n; ++i) { w(i) = 1 + (int)(3 * U(g)); for (int j = 0; j < w(i); ++j) k.push_back(i); }
    M d(k.size(), 2); for (size_t i = 0; i < k.size(); ++i) d.row(i) = u.row(k[i]);
    std::cout << "n = " << n << (it == 0 ? ", gauss(.5)" : it == 1 ? ", clayton(4)" : ", U shape") << ": factor with weights 1 to 3: " << factor(u, w) << ", with repeated rows: " << factor(d, V()) << "\n"; }
  V one = V::Zero(50); one(3) = 1; const M u = Bicop().simulate(50, false, { 1 }); std::cout << "a single weight: factor " << factor(u, one) << "\n"; }

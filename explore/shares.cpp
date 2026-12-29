// the number of parameters of the library against finite differences: the derivative of the logarithm of each fitted value,
// before the margins are normalized, with respect to the logarithm of the weight of its own observation
#include <iostream>
#include <random>
#include <vinecopulib.hpp>
using namespace vinecopulib;
using M = Eigen::MatrixXd; using V = Eigen::VectorXd;
int main() {
  std::mt19937_64 g(3); std::uniform_real_distribution<> U; double worst = 0;
  for (int n : { 20, 60 }) for (int shape = 0; shape < 2; ++shape) for (int weighted = 0; weighted < 2; ++weighted) for (const char* me : { "constant", "linear", "quadratic" }) {
    M u(n, 2); for (int i = 0; i < n; ++i) { u(i, 0) = U(g); u(i, 1) = shape ? std::pow(2 * u(i, 0) - 1, 2) + .1 * U(g) : U(g); } u = tools_stats::to_pseudo_obs(u); if (tools_stats::swaps_pair(u)) u.col(0).swap(u.col(1));
    V w = V::Ones(n); if (weighted) for (int i = 0; i < n; ++i) w(i) = .1 + U(g);
    FitControlsBicop c({ BicopFamily::tll }); c.set_nonparametric_method(me); if (weighted) c.set_weights(w); Bicop b(BicopFamily::tll); b.fit(u, c);
    TllBicop t; const V gp = t.make_normal_grid(30); const M grid = tools_eigen::expand_grid(gp), zg = tools_stats::qnorm(grid), z = tools_stats::qnorm(tools_stats::pair_soft_pseudo_obs(u, weighted ? w : V(), 0.)); const Eigen::Matrix2d B = t.select_bandwidth(z, me, weighted ? w : V(), u);
    auto logc = [&](const V& a) { const V d = t.fit_local_likelihood(zg, z, B, me, a).density.cwiseQuotient(tools_stats::dnorm(zg).rowwise().prod()); M v = Eigen::Map<const M>(d.data(), 30, 30).transpose(); v.array() += TllBicop::regularization(); return V(tools_interpolation::InterpolationGrid(gp, v, 0).interpolate(u).array().log()); };
    double total = 0; const double h = 1e-4; for (int i = 0; i < n; ++i) { V a = w, d = w; a(i) *= std::exp(h); d(i) *= std::exp(-h); total += (logc(a)(i) - logc(d)(i)) / (2 * h); }
    std::cout << "n = " << n << (shape ? ", U shape, " : ", independence, ") << me << (weighted ? ", weights" : "") << ": library " << b.get_npars() << ", finite differences " << total << "\n"; worst = std::max(worst, std::fabs(total / b.get_npars() - 1)); }
  std::cout << "largest relative difference " << worst << "\n"; }

// exact functionals of the test copulas on the normal scale: correlation, ratio of int f^2 and of int (Laplacian f)^2 to a Gaussian's, for the copula scale int c^2 too
#include "held.hpp"
#include <cstdio>
int main() { auto v = all_cops(); for (auto& c : held_cops()) v.push_back(c); const int m = 321; const double L = 4, h = 2 * L / (m - 1);
  for (auto& c : v) { Eigen::MatrixXd z(m * m, 2); for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) z.row(i * m + j) << -L + i * h, -L + j * h; Eigen::VectorXd f = c.pdf(vinecopulib::tools_stats::pnorm(z)).cwiseProduct(vinecopulib::tools_stats::dnorm(z).rowwise().prod()); f /= f.sum() * h * h;
    const double rho = (f.array() * z.col(0).array() * z.col(1).array()).sum() * h * h, D = 1 - rho * rho; double r2 = 0; auto F = [&](int i, int j) { return f(i * m + j); };
    for (int i = 1; i < m - 1; ++i) for (int j = 1; j < m - 1; ++j) { const double xx = (F(i + 1, j) - 2 * F(i, j) + F(i - 1, j)) / (h * h), yy = (F(i, j + 1) - 2 * F(i, j) + F(i, j - 1)) / (h * h), xy = (F(i + 1, j + 1) - F(i + 1, j - 1) - F(i - 1, j + 1) + F(i - 1, j - 1)) / (4 * h * h); r2 += std::pow(xx + yy + 2 * rho * xy, 2); }
    r2 *= h * h; const double f2 = f.squaredNorm() * h * h * 4 * M_PI * std::sqrt(D), R = r2 / (1 / (2 * M_PI) / std::sqrt(D)); // int (tr(S Hess g))^2 = 2 / (4 pi sqrt|S|) for a bivariate normal
    printf("%s;%.4f;%.4f;%.4f\n", c.name.c_str(), rho, f2, R); } }

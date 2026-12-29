// ace() and pairwise_mcor() of origin/main (moving average, iterated), for comparison
#pragma once
#include <unsupported/Eigen/FFT>
#include <vinecopulib.hpp>
namespace main_ace {
using namespace vinecopulib; using tools_stats::swaps_pair;
inline size_t
next_power_of_two(size_t n)
{
  size_t power = 1;
  while (power < n) {
    power *= 2;
  }
  return power;
}

//! reusable state for the FFT window smoother: the plan, the window
//! transform, and the scratch buffers only depend on (fftSize, wl), which is
//! constant across all `win` calls of one `ace` run
struct SmoothingWorkspace
{
  Eigen::FFT<double> fft;
  Eigen::VectorXd xx;
  Eigen::VectorXcd win_fft, tmp1, tmp2;
  size_t fft_size{ 0 };
  size_t wl{ 0 };
};

//! window smoother
inline Eigen::VectorXd
win(const Eigen::VectorXd& x, size_t wl, SmoothingWorkspace& ws)
{
  size_t n = x.size();
  // pad length to powers of 2 to force FFT to use its fastest algorithm
  size_t fftSize = next_power_of_two(n + 2 * wl);

  if ((ws.fft_size != fftSize) || (ws.wl != wl)) {
    // the conjugated window transform is constant; compute it once
    Eigen::VectorXd yy = Eigen::VectorXd::Zero(fftSize);
    yy.head(2 * wl + 1) = Eigen::VectorXd::Ones(2 * wl + 1);
    Eigen::VectorXcd tmp = ws.fft.fwd(yy);
    ws.win_fft = tmp.conjugate();
    ws.xx = Eigen::VectorXd::Zero(fftSize);
    ws.fft_size = fftSize;
    ws.wl = wl;
  }

  ws.xx.setZero();
  ws.xx.segment(2 * wl, n) = x;
  ws.fft.fwd(ws.tmp1, ws.xx);
  ws.tmp1 = ws.tmp1.cwiseProduct(ws.win_fft);
  ws.fft.inv(ws.tmp2, ws.tmp1);

  Eigen::VectorXd result = ws.tmp2.real().segment(wl, n);
  result /= 2.0 * static_cast<double>(wl) + 1.0;
  result.head(wl).setConstant(result(wl));
  result.tail(wl).setConstant(result(n - wl - 1));

  return result;
}

//! helper routine for ace (In R, this would be win(x[ind], wl)[ranks])
inline Eigen::VectorXd
cef(const Eigen::VectorXd& x,
    const Eigen::Matrix<size_t, Eigen::Dynamic, 1>& ind,
    const Eigen::Matrix<size_t, Eigen::Dynamic, 1>& ranks,
    size_t wl,
    SmoothingWorkspace& ws)
{
  Eigen::VectorXd cey = x(ind);
  cey = win(cey, wl, ws);
  return cey(ranks);
}

//! alternating conditional expectation algorithm
inline Eigen::MatrixXd
ace(const Eigen::MatrixXd& data,                        // data
    const Eigen::VectorXd& weights = Eigen::VectorXd(), // weights
    size_t wl = 0,                // window length for the smoother
    size_t outer_iter_max = 100,  // max number of outer iterations
    size_t inner_iter_max = 10,   // max number of inner iterations
    double outer_abs_tol = 2e-15, // outer stopping criterion
    double inner_abs_tol = 1e-4)  // inner stopping criterion
{
  // sample size and memory allocation for the outer/inner loops
  size_t n = data.rows();
  Eigen::VectorXd tmp(n);

  size_t nw = weights.size();
  Eigen::VectorXd w(n);
  if (nw == 0) {
    w = Eigen::VectorXd::Ones(n);
  } else {
    if (nw != n) {
      throw std::runtime_error("weights should have a length equal to "
                               "the number of rows in data");
    }
    w = weights;
  }

  // default window size
  double n_dbl = static_cast<double>(n);
  if (wl == 0) {
    wl = static_cast<size_t>(std::ceil(n_dbl / 5));
  }

  // assign order/ranks to ind/ranks
  Eigen::Matrix<size_t, Eigen::Dynamic, 2> ind(n, 2);
  Eigen::Matrix<size_t, Eigen::Dynamic, 2> ranks(n, 2);
  for (size_t i = 0; i < 2; i++) {
    std::vector<double> xvec(data.data() + n * i, data.data() + n * (i + 1));
    auto order = tools_stl::get_order(xvec);
    for (auto j : order) {
      ind(j, i) = order[j];
      ranks(order[j], i) = j;
    }
  }

  // initialize output
  Eigen::MatrixXd phi = ranks.cast<double>();
  phi.array() -= (n_dbl - 1.0) / 2.0 - 1.0;
  phi /= std::sqrt(n_dbl * (n_dbl - 1.0) / 12.0);
  if (nw > 0) {
    phi.col(0) = phi.col(0).cwiseProduct(w);
    phi.col(1) = phi.col(1).cwiseProduct(w);
  }

  // initialize variables for the outer loop
  size_t outer_iter = 1;
  double outer_eps = 1.0;
  double outer_abs_err = 1.0;
  SmoothingWorkspace ws;

  // outer loop (expectation of the first variable given the second)
  while (outer_iter <= outer_iter_max && outer_abs_err > outer_abs_tol) {
    // initialize variables for the inner loop
    size_t inner_iter = 1;
    double inner_eps = 1.0;
    double inner_abs_err = 1.0;

    // inner loop (expectation of the second variable given the first)
    while (inner_iter <= inner_iter_max && inner_abs_err > inner_abs_tol) {
      // conditional expectation
      phi.col(1) =
        cef(phi.col(0).cwiseProduct(w), ind.col(1), ranks.col(1), wl, ws);

      // center and standardize
      double m1 = phi.col(1).sum() / n_dbl;
      phi.col(1).array() -= m1;
      double s1 = std::sqrt(phi.col(1).cwiseAbs2().sum() / (n_dbl - 1));
      phi.col(1) /= s1;

      // compute error and increase step
      inner_abs_err = inner_eps;
      tmp = (phi.col(1) - phi.col(0));
      inner_eps = tmp.cwiseAbs2().sum() / n_dbl;
      inner_abs_err = std::fabs(inner_abs_err - inner_eps);
      inner_iter = inner_iter + 1;
    }

    // conditional expectation
    phi.col(0) =
      cef(phi.col(1).cwiseProduct(w), ind.col(0), ranks.col(0), wl, ws);

    // center and standardize
    double m0 = phi.col(0).sum() / n_dbl;
    phi.col(0).array() -= m0;
    double s0 = std::sqrt(phi.col(0).cwiseAbs2().sum() / (n_dbl - 1));
    phi.col(0) /= s0;

    // compute error and increase step
    outer_abs_err = outer_eps;
    tmp = (phi.col(1) - phi.col(0));
    outer_eps = tmp.cwiseAbs2().sum() / n_dbl;
    outer_abs_err = std::fabs(outer_abs_err - outer_eps);
    outer_iter = outer_iter + 1;
  }

  // return result
  return phi;
}

//! @name Dependence measures
//! @{

//! calculates the pairwise maximum correlation coefficient.
//!
//! @details Symmetric in the two variables, as the measure is by definition.
inline double
pairwise_mcor(const Eigen::MatrixXd& x, const Eigen::VectorXd& weights)
{
  // ACE updates one variable first, so the pair is put in its own order
  Eigen::MatrixXd v = x.leftCols(2);
  if (swaps_pair(v)) {
    v.col(0).swap(v.col(1));
  }
  Eigen::MatrixXd phi = ace(v, weights);
  return wdm::wdm(phi, "cor", weights)(0, 1);
}
}

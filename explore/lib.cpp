// compile with -DAPI=L_x -Dvinecopulib=lib_x -DVARIANT=0 (main), 1 (#823), 2 (the first version of the new rule), 3 (new)
#include "lib.hpp"
#include <vinecopulib.hpp>
using namespace vinecopulib;
using M = Eigen::MatrixXd; using V = Eigen::VectorXd;
namespace API {
static double band(const M& ps, const V& w, const M& obs, const std::string& types) { const M z = tools_stats::qnorm(ps); (void)obs; (void)types;
#if VARIANT == 1
  const Eigen::Matrix2d B = TllBicop().select_bandwidth(ps, z, "constant", w);
#elif VARIANT == 3
  TllBicop m; m.var_types_ = { types.substr(0, 1), types.substr(1, 1) }; const Eigen::Matrix2d B = m.select_bandwidth(z, "constant", w, obs);
#else
  const Eigen::Matrix2d B = TllBicop().select_bandwidth(z, "constant", w);
#endif
  return B(0, 0) * std::pow((double)ps.rows(), 1. / 3); }
double factor(const M& ps, const V& w, const M& obs) { return band(ps, w, obs, "cc"); }
double statistic(const M& ps, const V& w, const M& obs) { (void)obs;
#if VARIANT == 0
  return tools_stats::pairwise_mcor(ps, w);
#elif VARIANT == 1
  return tools_stats::pseudo_obs_mcor(ps, w);
#else
  const M z = tools_stats::qnorm(ps); const double cor = wdm::wdm(z, "cor", w)(0, 1);
#if VARIANT == 2
  return tools_stats::relative_curvature(z, cor, w);
#else
  const V a = w.size() ? V(w / w.sum()) : V(V::Constant(z.rows(), 1. / z.rows())); return tools_stats::relative_curvature(z, cor, a, a.dot(TllBicop::multiplicity(obs, tools_stats::default_soft_scale(), a)));
#endif
#endif
}
LibFit fit(const M& u, const std::string& types, const std::string& method, const V& w, const M& g, const M& t) {
  FitControlsBicop c({ BicopFamily::tll }); c.set_nonparametric_method(method); if (w.size()) c.set_weights(w);
  Bicop b(BicopFamily::tll); b.set_var_types({ types.substr(0, 1), types.substr(1, 1) }); b.fit(u, c); LibFit o; o.ll = b.get_loglik(); o.npars = b.get_npars(); if (t.rows()) o.t = b.pdf(t);
  const bool d = types != "cc"; const M ps = tools_stats::pair_soft_pseudo_obs(u, w, d ? tools_stats::default_soft_scale() : 0.0); M obs = u.leftCols(2); if (d) obs = .5 * (obs + u.rightCols(2)); o.factor = band(ps, w, obs, types);
  b.set_var_types({ "c", "c" }); if (g.rows()) o.g = b.pdf(g); return o; }
}

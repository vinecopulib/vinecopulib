// fs: tll, ti (tll or independence), par, all; cr: a criterion, +trunc and +thr to select the truncation level and the threshold
// compiled once per version with -Dvinecopulib=vc_X -DAPI=api_X; see build.sh for the versions
#include <vinecopulib.hpp>
#include "api.hpp"
using namespace vinecopulib;
static std::vector<BicopFamily> fset(const std::string& s){ return s=="tll"?std::vector<BicopFamily>{BicopFamily::tll}: s=="ti"?std::vector<BicopFamily>{BicopFamily::indep,BicopFamily::tll}: s=="par"?bicop_families::parametric: bicop_families::all; }
namespace API {
VOut vine(const Eigen::MatrixXd& u, const std::string& fs, const std::string& me, const std::string& cr, const Eigen::MatrixXd& t){
  FitControlsVinecop c(fset(fs)); c.set_nonparametric_method(me); c.set_selection_criterion(cr.substr(0,cr.find('+'))); c.set_num_threads(1); if(cr.find("+trunc")!=std::string::npos)c.set_select_trunc_lvl(true); if(cr.find("+thr")!=std::string::npos)c.set_select_threshold(true);
  Vinecop v(u.cols()); v.select(u,c);
  Eigen::VectorXd lp=v.pdf(t).array().max(1e-300).log();
  VOut o{lp.mean(),lp.minCoeff(),v.loglik(u),v.get_npars(),0,0,0};
  for(auto&tr:v.get_all_families())for(auto f:tr){++o.npairs; o.ntll+=f==BicopFamily::tll; o.nind+=f==BicopFamily::indep;}
  return o; }
BOut biv(const Eigen::MatrixXd& u, const std::string& fs, const std::string& me, const std::string& cr, double mult, const Eigen::MatrixXd& t, const std::vector<std::string>& vt, const Eigen::VectorXd& w){
  FitControlsBicop c(fset(fs)); c.set_nonparametric_method(me); c.set_selection_criterion(cr); c.set_nonparametric_mult(mult); if(w.size())c.set_weights(w);
  Bicop b(BicopFamily::indep,0,Eigen::MatrixXd(),vt); b.select(u,c);
  BOut o; o.fam=b.get_family_name(); o.in=b.loglik(u); o.npars=b.get_npars(); o.lp=b.pdf(t).array().max(1e-300).log(); o.cmax=b.get_family()==BicopFamily::tll?b.get_parameters().maxCoeff():0; return o; }
}

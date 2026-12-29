#pragma once
#include <vinecopulib.hpp>
#include <functional>
#include <random>
#include <memory>
struct Cop { std::string name; std::function<Eigen::VectorXd(const Eigen::MatrixXd&)> pdf; std::function<Eigen::MatrixXd(int,uint64_t)> sim; double truth=-1; };
using RNG=std::mt19937_64;
inline Cop par(const std::string& nm, vinecopulib::BicopFamily f,int rot,std::vector<double> p){
  Eigen::MatrixXd P(p.size(),1); for(size_t i=0;i<p.size();++i)P(i,0)=p[i];
  auto b=std::make_shared<vinecopulib::Bicop>(f,rot,P);
  return {nm,[b](const Eigen::MatrixXd&u){return b->pdf(u);},[b](int n,uint64_t s){return b->simulate(n,false,{(int)(s%1000003),(int)(s/1000003)});}};
}
inline Cop gmix(double p,double r){
  auto a=par("",vinecopulib::BicopFamily::gaussian,0,{r}), b=par("",vinecopulib::BicopFamily::gaussian,0,{-r});
  char nm[64]; snprintf(nm,64,"gmix(%.2f,%.2f)",p,r);
  Cop c; c.name=nm; c.pdf=[=](const Eigen::MatrixXd&u)->Eigen::VectorXd{return p*a.pdf(u)+(1-p)*b.pdf(u);};
  c.sim=[=](int n,uint64_t s){Eigen::MatrixXd x=a.sim(n,s),y=b.sim(n,s+77); RNG g(s);std::uniform_real_distribution<>U; for(int i=0;i<n;++i) if(U(g)>=p) x.row(i)=y.row(i); return x;};
  c.truth=std::max(std::fabs((2*p-1)*r),r*r); return c;
}
inline double nd(double x,double s){return std::exp(-0.5*x*x/s/s)/s/std::sqrt(2*M_PI);}
inline double refl(double x){ x=std::fmod(x,2.0); if(x<0)x+=2; return x>1?2-x:x; }
inline Cop tent(double c0,double s){
  auto T=[=](double u){return u<c0?u/c0:(1-u)/(1-c0);};
  char nm[64]; snprintf(nm,64,"tent(%.2f,%.2f)",c0,s); Cop c; c.name=nm;
  c.pdf=[=](const Eigen::MatrixXd&u){Eigen::VectorXd r(u.rows());for(int i=0;i<u.rows();++i){double t=T(u(i,0)),v=u(i,1),q=0;for(int k=-2;k<=2;++k)q+=nd(v-t+2*k,s)+nd(v+t+2*k,s);r(i)=q;}return r;};
  c.sim=[=](int n,uint64_t sd){RNG g(sd);std::uniform_real_distribution<>U;std::normal_distribution<>N;Eigen::MatrixXd x(n,2);for(int i=0;i<n;++i){x(i,0)=U(g);x(i,1)=refl(T(x(i,0))+s*N(g));}return x;};
  return c;
}
inline Cop frac(int k,double s){
  char nm[64]; snprintf(nm,64,"frac(%d,%.2f)",k,s); Cop c; c.name=nm;
  c.pdf=[=](const Eigen::MatrixXd&u){Eigen::VectorXd r(u.rows());for(int i=0;i<u.rows();++i){double d=u(i,1)-k*u(i,0);d-=std::floor(d);double q=0;for(int j=-3;j<=3;++j)q+=nd(d+j,s);r(i)=q;}return r;};
  c.sim=[=](int n,uint64_t sd){RNG g(sd);std::uniform_real_distribution<>U;std::normal_distribution<>N;Eigen::MatrixXd x(n,2);for(int i=0;i<n;++i){x(i,0)=U(g);double v=k*x(i,0)+s*N(g);x(i,1)=v-std::floor(v);}return x;};
  c.truth=std::exp(-2*M_PI*M_PI*s*s); return c;
}
inline Cop board(int K,double th){
  char nm[64]; snprintf(nm,64,"board(%d,%.2f)",K,th); Cop c; c.name=nm;
  auto sg=[=](double u){return (((int)std::floor(u*K))%2)?-1.0:1.0;};
  c.pdf=[=](const Eigen::MatrixXd&u){Eigen::VectorXd r(u.rows());for(int i=0;i<u.rows();++i)r(i)=1+th*sg(u(i,0))*sg(u(i,1));return r;};
  c.sim=[=](int n,uint64_t sd){RNG g(sd);std::uniform_real_distribution<>U;Eigen::MatrixXd x(n,2);for(int i=0;i<n;){double a=U(g),b=U(g);if(U(g)*(1+th)<1+th*sg(a)*sg(b)){x(i,0)=a;x(i,1)=b;++i;}}return x;};
  c.truth=th; return c;
}
inline Cop block(double p){
  char nm[64]; snprintf(nm,64,"block(%.2f)",p); Cop c; c.name=nm;
  c.pdf=[=](const Eigen::MatrixXd&u){Eigen::VectorXd r(u.rows());for(int i=0;i<u.rows();++i){bool a=u(i,0)<p,b=u(i,1)<p;r(i)=a!=b?0:(a?1/p:1/(1-p));}return r;};
  c.sim=[=](int n,uint64_t sd){RNG g(sd);std::uniform_real_distribution<>U;Eigen::MatrixXd x(n,2);for(int i=0;i<n;++i){bool a=U(g)<p;for(int j=0;j<2;++j)x(i,j)=a?p*U(g):p+(1-p)*U(g);}return x;};
  c.truth=1; return c;
}
inline double svd_truth(const Cop& c){ // second singular value of the density on a 400 x 400 midpoint grid
  const int m=400; Eigen::MatrixXd g(m*m,2); for(int i=0;i<m;++i)for(int j=0;j<m;++j)g.row(i*m+j)<<(i+.5)/m,(j+.5)/m;
  Eigen::VectorXd v=c.pdf(g); Eigen::MatrixXd P=Eigen::Map<Eigen::MatrixXd>(v.data(),m,m); P/=P.sum();
  Eigen::VectorXd r=P.rowwise().sum(),q=P.colwise().sum(); P=r.cwiseSqrt().cwiseInverse().asDiagonal()*P*q.cwiseSqrt().cwiseInverse().asDiagonal();
  P-=r.cwiseSqrt()*q.cwiseSqrt().transpose();
  Eigen::VectorXd z=Eigen::VectorXd::Random(m); double s=0; for(int k=0;k<500;++k){Eigen::VectorXd y=P*z;z=P.transpose()*y;s=std::sqrt(z.norm());z.normalize();} 
  return (P*z).norm(); }
inline std::vector<Cop> all_cops(){
  using F=vinecopulib::BicopFamily; std::vector<Cop> v;
  v.push_back({"indep",[](const Eigen::MatrixXd&u){return Eigen::VectorXd(Eigen::VectorXd::Ones(u.rows()));},[](int n,uint64_t s){RNG g(s);std::uniform_real_distribution<>U;Eigen::MatrixXd x(n,2);for(int i=0;i<n;++i){x(i,0)=U(g);x(i,1)=U(g);}return x;},0});
  for(double r:{0.2,0.5,0.8,0.95}){auto c=par("gauss("+std::to_string(r).substr(0,4)+")",F::gaussian,0,{r});c.truth=r;v.push_back(c);}
  v.push_back(par("t(0,2)",F::student,0,{0,2.01})); v.push_back(par("t(0,4)",F::student,0,{0,4})); v.push_back(par("t(.2,2)",F::student,0,{0.2,2.01}));v.push_back(par("t(.5,3)",F::student,0,{0.5,3}));
  v.push_back(par("clayton(1)",F::clayton,0,{1}));v.push_back(par("clayton(4)",F::clayton,0,{4}));v.push_back(par("frank(5)",F::frank,0,{5}));v.push_back(par("gumbel(1.5)",F::gumbel,0,{1.5}));v.push_back(par("joe(3)",F::joe,0,{3}));
  v.push_back(par("tawn(.9,.2,4)",F::tawn,0,{.9,.2,4}));
  for(double p:{.5,.55,.6,.65,.7,.8}) v.push_back(gmix(p,.95));
  v.push_back(gmix(.6,.8));v.push_back(gmix(.7,.8));
  for(double c:{.5,.6,.7,.8}) v.push_back(tent(c,.05));
  v.push_back(tent(.65,.15));
  for(int k:{1,2,3,5}) v.push_back(frac(k,.05));
  v.push_back(frac(2,.12));v.push_back(frac(3,.12));
  for(int K:{2,4,6,8}) v.push_back(board(K,.8));
  v.push_back(block(.3));
  for(auto&c:v) if(c.truth<0) c.truth=svd_truth(c);
  return v; }

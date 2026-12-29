// truth: samplers with their own log-density; written for this review
#pragma once
#include <vinecopulib.hpp>
#include <random>
#include <functional>
#include <memory>
#include <fstream>
#include <sstream>
#include <map>
using M=Eigen::MatrixXd; using V=Eigen::VectorXd; using RNG=std::mt19937_64;
inline double Phi(double x){return 0.5*std::erfc(-x/std::sqrt(2.));} inline double phi_(double x){return std::exp(-.5*x*x)/std::sqrt(2*M_PI);}
struct Pair { virtual ~Pair(){} virtual double pdf(double v,double u) const=0; virtual double h(double v,double u) const=0; // H(u|v)
  virtual double hinv(double v,double p) const { double a=0,b=1; for(int i=0;i<48;++i){double m=.5*(a+b); (h(v,m)<p?a:b)=m;} return .5*(a+b);} };
struct PPar:Pair{ std::shared_ptr<vinecopulib::Bicop> b; PPar(vinecopulib::BicopFamily f,int rot,std::vector<double> p){M P(p.size(),1);for(size_t i=0;i<p.size();++i)P(i,0)=p[i];b=std::make_shared<vinecopulib::Bicop>(f,rot,P);}
  static M r(double v,double u){M x(1,2);x<<v,u;return x;}
  double pdf(double v,double u)const override{return b->pdf(r(v,u))(0);} double h(double v,double u)const override{return b->hfunc1(r(v,u))(0);} double hinv(double v,double p)const override{return b->hinv1(r(v,p))(0);} };
struct PMix:Pair{ double p; std::shared_ptr<Pair> a,b; PMix(double p,std::shared_ptr<Pair> a,std::shared_ptr<Pair> b):p(p),a(a),b(b){}
  double pdf(double v,double u)const override{return p*a->pdf(v,u)+(1-p)*b->pdf(v,u);} double h(double v,double u)const override{return p*a->h(v,u)+(1-p)*b->h(v,u);} };
struct PTent:Pair{ double c,s; PTent(double c,double s):c(c),s(s){} double T(double v)const{return v<c?v/c:(1-v)/(1-c);}
  double pdf(double v,double u)const override{double t=T(v),q=0;for(int k=-2;k<=2;++k)q+=(phi_((u-t+2*k)/s)+phi_((u+t+2*k)/s))/s;return q;}
  double h(double v,double u)const override{double t=T(v),q=0;for(int k=-2;k<=2;++k)q+=Phi((u-t+2*k)/s)-Phi((-t+2*k)/s)+Phi((u+t+2*k)/s)-Phi((t+2*k)/s);return q;} };
struct PCos:Pair{ int k;double th; PCos(int k,double th):k(k),th(th){} double pdf(double v,double u)const override{return 1+th*std::cos(2*M_PI*k*u)*std::cos(2*M_PI*k*v);} double h(double v,double u)const override{return u+th*std::cos(2*M_PI*k*v)*std::sin(2*M_PI*k*u)/(2*M_PI*k);} };
struct Truth { std::string name; int d; std::function<M(int,RNG&)> sim; std::function<V(const M&)> lpdf; };
using F=vinecopulib::BicopFamily; using PP=std::shared_ptr<Pair>;
inline double U01(RNG&g){return std::uniform_real_distribution<>(1e-9,1-1e-9)(g);}
inline PP rpar(double tau,int kind,RNG&g){ // a random parametric pair with this tau
  static const std::vector<F> fam={F::gaussian,F::student,F::clayton,F::gumbel,F::frank,F::joe,F::bb1,F::bb7,F::tawn};
  F f=kind==0?F::gaussian:kind==2?F::student:fam[std::uniform_int_distribution<>(0,8)(g)]; double at=std::fabs(tau); int rot=0;
  auto rhot=std::sin(M_PI/2*tau);
  if(f==F::gaussian) return std::make_shared<PPar>(f,0,std::vector<double>{rhot});
  if(f==F::student) return std::make_shared<PPar>(f,0,std::vector<double>{rhot,3+3*U01(g)});
  if(f==F::frank){ vinecopulib::Bicop b(f); return std::make_shared<PPar>(f,0,std::vector<double>{b.tau_to_parameters(tau)(0)}); }
  rot=(tau<0?90:0)+(U01(g)<.5?180:0); at=std::max(at,.03);
  if(f==F::clayton||f==F::gumbel||f==F::joe){ vinecopulib::Bicop b(f); return std::make_shared<PPar>(f,rot,std::vector<double>{b.tau_to_parameters(at)(0)}); }
  if(f==F::bb1){double th=std::max(at,.02); double de=1/(1-at)/(1+th/2); if(de<1){de=1;th=2*at/(1-at);} return std::make_shared<PPar>(f,rot,std::vector<double>{th,std::max(de,1.)});}
  if(f==F::bb7) return std::make_shared<PPar>(f,rot,std::vector<double>{1+at,2*at/(1-at)*.6+.05});
  return std::make_shared<PPar>(f,rot,std::vector<double>{.5+.5*U01(g),.5+.5*U01(g),1/(1-at)});
}
// C- or D-vine with own recursions; pairs[t][e]
inline Truth vine_truth(const std::string&nm,int d,bool cv,std::vector<std::vector<PP>> P){ Truth T; T.name=nm;T.d=d;
  if(cv){ // pairs[t][e]: root t with variable t+1+e given 0..t-1
    T.sim=[=](int n,RNG&g){M x(n,d);std::vector<std::vector<double>> v(d,std::vector<double>(d+1));for(int i=0;i<n;++i){for(int j=0;j<d;++j){double w=U01(g);for(int k=j-1;k>=0;--k)w=P[k][j-k-1]->hinv(v[k][k],w);x(i,j)=w;v[j][0]=w;for(int k=0;k<j;++k)v[j][k+1]=std::min(std::max(P[k][j-k-1]->h(v[k][k],v[j][k]),1e-10),1-1e-10);}}return x;};
    T.lpdf=[=](const M&x){V r=V::Zero(x.rows());std::vector<double> v(d);for(int i=0;i<x.rows();++i){for(int j=0;j<d;++j)v[j]=x(i,j);for(int k=0;k<d-1;++k)for(int j=k+1;j<d;++j){r(i)+=std::log(std::max(P[k][j-k-1]->pdf(v[k],v[j]),1e-300));v[j]=std::min(std::max(P[k][j-k-1]->h(v[k],v[j]),1e-10),1-1e-10);}}return r;};
  } return T; }
inline M rcorr(int d,double s,RNG&g){ std::normal_distribution<> N; M A(d,d);for(int i=0;i<d*d;++i)A(i)=N(g)*s; V b(d);for(int i=0;i<d;++i)b(i)=N(g);M C=A*A.transpose()/d+b*b.transpose()+M::Identity(d,d)*.3;V q=C.diagonal().cwiseSqrt().cwiseInverse();return q.asDiagonal()*C*q.asDiagonal();}
inline V mvn_l(const M&z,const V&m,const M&C){ Eigen::LLT<M> L(C);M y=L.matrixL().solve((z.rowwise()-m.transpose()).transpose());double ld=0;for(int i=0;i<C.rows();++i)ld+=std::log(L.matrixLLT()(i,i));return (-.5*y.colwise().squaredNorm().transpose().array()-ld-.5*C.rows()*std::log(2*M_PI)).matrix();}
// a mixture of normals, with its margins
inline Truth mixn(const std::string&nm,int d,std::vector<double> w,std::vector<V> mu,std::vector<M> C){Truth T;T.name=nm;T.d=d;int K=w.size();std::vector<M> L;for(auto&c:C)L.push_back(Eigen::LLT<M>(c).matrixL());
  auto cdf=[=](int j,double y){double s=0;for(int k=0;k<K;++k)s+=w[k]*Phi((y-mu[k](j))/std::sqrt(C[k](j,j)));return s;};auto mp=[=](int j,double y){double s=0;for(int k=0;k<K;++k){double e=std::sqrt(C[k](j,j));s+=w[k]*phi_((y-mu[k](j))/e)/e;}return s;};
  T.sim=[=](int n,RNG&g){std::normal_distribution<>N;M x(n,d);for(int i=0;i<n;++i){double a=U01(g);int k=0;while(k<K-1&&a>w[k])a-=w[k++];V z(d);for(int j=0;j<d;++j)z(j)=N(g);z=mu[k]+L[k]*z;for(int j=0;j<d;++j)x(i,j)=std::min(std::max(cdf(j,z(j)),1e-10),1-1e-10);}return x;};
  T.lpdf=[=](const M&x){M z(x.rows(),d);V r=V::Zero(x.rows());for(int i=0;i<x.rows();++i)for(int j=0;j<d;++j){double a=-12,b=12;for(int q=0;q<50;++q){double m=.5*(a+b);(cdf(j,m)<x(i,j)?a:b)=m;}z(i,j)=.5*(a+b);r(i)-=std::log(mp(j,z(i,j)));}M l(x.rows(),K);for(int k=0;k<K;++k)l.col(k)=mvn_l(z,mu[k],C[k]).array()+std::log(w[k]);for(int i=0;i<x.rows();++i){double m=l.row(i).maxCoeff();r(i)+=m+std::log((l.row(i).array()-m).exp().sum());}return r;};
  return T;}
inline PP nonmono(RNG&g){ int k=std::uniform_int_distribution<>(0,3)(g);auto G=[&](double r){return std::make_shared<PPar>(F::gaussian,0,std::vector<double>{r});};
  if(k==0) return std::make_shared<PMix>(.4+.3*U01(g),G(.7+.25*U01(g)),G(-.7-.25*U01(g))); if(k==1) return std::make_shared<PTent>(.3+.4*U01(g),.08+.15*U01(g)); if(k==2) return std::make_shared<PCos>(1,.7+.3*U01(g));
  return std::make_shared<PMix>(.5,std::make_shared<PPar>(F::clayton,0,std::vector<double>{3+2*U01(g)}),std::make_shared<PPar>(F::clayton,90,std::vector<double>{3+2*U01(g)})); }
inline const std::vector<std::string>& designs(){static std::vector<std::string> v={"par","gauss","student","nm2","nmall","regime","clusters"};return v;}
inline Truth make_truth(const std::string&nm,int d,uint64_t seed){ RNG g(seed);
  if(nm=="regime"){V z=V::Zero(d);M A=rcorr(d,1,g),B=rcorr(d,1,g);return mixn(nm,d,{.5,.5},{z,z},{A,B});}
  if(nm=="clusters"){std::normal_distribution<>N;std::vector<V> m;std::vector<M> C;for(int k=0;k<3;++k){V a(d);for(int j=0;j<d;++j)a(j)=1.8*N(g);m.push_back(a);C.push_back(rcorr(d,1,g));}return mixn(nm,d,{.45,.35,.2},m,C);}
  std::vector<std::vector<PP>> P(d-1);int kind=nm=="gauss"?0:nm=="student"?2:1;
  for(int t=0;t<d-1;++t)for(int e=0;e<d-1-t;++e){double tau=(U01(g)<.7?1:-1)*(.35+.35*U01(g))*std::pow(.5,t);P[t].push_back(rpar(tau,kind,g));}
  if(nm=="nm2"){P[0][0]=nonmono(g);P[0][1]=nonmono(g);} if(nm=="nmall"){for(auto&q:P[0])q=nonmono(g);P[1][0]=nonmono(g);}
  if(nm=="nm1")for(auto&q:P[0])q=nonmono(g); if(nm=="par1"||nm=="nm1"||nm=="indep")for(int t=nm=="indep"?0:1;t<d-1;++t)for(auto&q:P[t])q=std::make_shared<PPar>(F::gaussian,0,std::vector<double>{0.}); // independence after the first tree, or everywhere
  return vine_truth(nm,d,true,P);}
inline M read_txt(const std::string&f){std::ifstream i(f);std::string l;std::vector<std::vector<double>> r;while(std::getline(i,l)){std::istringstream s(l);std::vector<double> v;double x;while(s>>x)v.push_back(x);r.push_back(v);}M m(r.size(),r.at(0).size());for(size_t a=0;a<r.size();++a)for(size_t b=0;b<r[a].size();++b)m(a,b)=r[a][b];return m;}
// ranks of the test points in the training sample
inline M through(const M&tr,const M&te){M u(te.rows(),te.cols());int n=tr.rows();for(int j=0;j<tr.cols();++j){std::vector<double> s(tr.col(j).data(),tr.col(j).data()+n);std::sort(s.begin(),s.end());for(int i=0;i<te.rows();++i){auto a=std::lower_bound(s.begin(),s.end(),te(i,j))-s.begin(),b=std::upper_bound(s.begin(),s.end(),te(i,j))-s.begin();u(i,j)=(.5*(a+b)+.5)/(n+1.);}}return u;}

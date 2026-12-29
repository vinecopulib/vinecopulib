// from the independent review. vsim THREADS MODE d n reps configs(comma) designs(comma) ; MODE sim|real ; config fs:method:criterion; VERS, DATA and TLLCOUNT (see ../count.hpp) in the environment; with BOOT set, the vines are fitted to a bootstrap sample of the training rows
#include "truth.hpp"
#include "api.hpp"
#include <thread>
#include <atomic>
#include <mutex>
#include <cstdio>
static std::vector<std::string> split(const std::string&s,char c){std::vector<std::string> r;std::stringstream i(s);std::string t;while(std::getline(i,t,c))r.push_back(t);return r;}
int main(int argc,char**argv){int nt=atoi(argv[1]);std::string mode=argv[2];int d=atoi(argv[3]),n=atoi(argv[4]),reps=atoi(argv[5]);auto cf=split(argv[6],','),ds=split(argv[7],',');double limit=argc>8?atof(argv[8]):1e9;const std::string VERS=getenv("VERS")?getenv("VERS"):"PNT";auto t0=std::chrono::steady_clock::now();
  std::map<std::string,M> dat;if(mode=="real")for(auto&s:ds)dat[s]=read_txt(std::string(getenv("DATA"))+"/"+s+".txt");
  struct J{std::string ds;int r;};std::vector<J> jobs;for(int r=0;r<reps;++r)for(auto&s:ds)jobs.push_back({s,r});std::atomic<size_t> next{0};std::mutex mu;
  auto work=[&]{for(size_t q;(q=next++)<jobs.size();){if(std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()>limit)return;auto&j=jobs[q];uint64_t sd=1000003ull*(j.r+1)+17*d+n+std::hash<std::string>{}("s"+j.ds)%99991;M u,t;double lt=NAN;int dd=d;
      if(mode=="sim"){Truth T=make_truth(j.ds,d,sd);RNG g(sd+5);M x=T.sim(n,g);u=vinecopulib::tools_stats::to_pseudo_obs(x);t=T.sim(4000,g);lt=T.lpdf(t).mean();}
      else{const M&D=dat[j.ds];if(D.rows()<n+100)continue;RNG g(sd);std::vector<int> id(D.rows());for(size_t i=0;i<id.size();++i)id[i]=i;std::shuffle(id.begin(),id.end(),g);int m=std::min<int>(4000,D.rows()-n);M a(n,D.cols()),b(m,D.cols());for(int i=0;i<n;++i)a.row(i)=D.row(id[i]);for(int i=0;i<m;++i)b.row(i)=D.row(id[n+i]);u=vinecopulib::tools_stats::to_pseudo_obs(a);t=through(a,b);dd=D.cols();}
      if(getenv("BOOT")){RNG g(sd+7);const M a=u;for(int i=0;i<n;++i)u.row(i)=a.row(std::uniform_int_distribution<int>(0,n-1)(g));u=vinecopulib::tools_stats::to_pseudo_obs(u);}
      for(auto&c:cf){auto k=split(c,':');std::string out;for(char v:VERS){auto f=v=='M'?api_M::vine:v=='P'?api_P::vine:v=='N'?api_N::vine:api_T::vine;char b[300];try{VOut o=f(u,k[0],k[1],k[2],t);snprintf(b,300,"%s,%s,%d,%d,%d,%s,%s,%s,%c,%.6f,%.6f,%.3f,%.6f,%.3f,%d,%d,%d\n",mode.c_str(),j.ds.c_str(),dd,n,j.r,k[0].c_str(),k[1].c_str(),k[2].c_str(),v,lt,o.out,o.worst,o.in/n,o.npars,o.ntll,o.nind,o.npairs);}catch(std::exception&e){snprintf(b,300,"EXC,%s,%d,%d,%d,%s,%c,%s\n",j.ds.c_str(),dd,n,j.r,c.c_str(),v,e.what());}out+=b;}
        std::lock_guard<std::mutex> l(mu);fputs(out.c_str(),stdout);fflush(stdout);} } };
  std::vector<std::thread> th;for(int i=0;i<nt;++i)th.emplace_back(work);for(auto&t:th)t.join();
  fprintf(stderr,"done %zu of %zu jobs in %.0f s\n",std::min(next.load(),jobs.size()),jobs.size(),std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());}

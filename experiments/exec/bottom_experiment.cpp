// Direct test of the within-pair correlation hypothesis for the BOTTOM completion.
// For a target lv-1 rep pair (s1,s2) (weight w1, s1-s2=s), the bottom NCF combines them iff
//   adm  = [ inf_norm([Ms1]-[Ms2]) <= ell0 ]      (collision-check over all m coords)
//   coll = 1 - (1 - p_c)^{R_lsh},  p_c = prod_{hashed k} (1-|diff_k|/b_k)_+   (large-GS coords)
// We measure, over many instances, E[adm], E[coll], E[adm*coll], and the marginal product
// E[adm]*E[coll]. If completions used in the model were p_adm*p_hash, that is the marginal
// product; the truth is E[adm*coll]. Positive within-pair correlation => E[adm*coll] > product.
#include "functions.h"
#include "cmdline.h"
#include <iostream>
#include <iomanip>
#include <random>
#include <functional>
#include <cmath>
using namespace std;

namespace {
bool sample_target_level1_pair(const secret& target, uint32_t cw, mt19937_64& gen,
                               secret& c1, secret& c2){
  struct Choice{int64_t a,b;};
  int d = target.size();
  vector<vector<vector<bool>>> seen(d+1, vector<vector<bool>>(cw+1, vector<bool>(cw+1,false)));
  vector<vector<vector<uint64_t>>> ways(d+1, vector<vector<uint64_t>>(cw+1, vector<uint64_t>(cw+1,0)));
  function<uint64_t(int,int,int)> cnt = [&](int idx,int r1,int r2)->uint64_t{
    if(r1<0||r2<0) return 0;
    if(idx==d) return (r1==0&&r2==0)?1:0;
    if(seen[idx][r1][r2]) return ways[idx][r1][r2];
    seen[idx][r1][r2]=true; uint64_t tot=0;
    if(target[idx]==1||target[idx]==-1){ tot+=cnt(idx+1,r1-1,r2); tot+=cnt(idx+1,r1,r2-1);}
    else { tot+=cnt(idx+1,r1,r2); tot+=cnt(idx+1,r1-1,r2-1); tot+=cnt(idx+1,r1-1,r2-1);}
    ways[idx][r1][r2]=tot; return tot;
  };
  if(cnt(0,cw,cw)==0) return false;
  c1.assign(d,0); c2.assign(d,0); int r1=cw,r2=cw;
  for(int idx=0; idx<d; idx++){
    vector<Choice> opt;
    if(target[idx]==1) opt={{1,0},{0,-1}};
    else if(target[idx]==-1) opt={{-1,0},{0,1}};
    else opt={{0,0},{1,1},{-1,-1}};
    vector<uint64_t> oc; uint64_t tot=0;
    for(auto&o:opt){ uint64_t c=cnt(idx+1,r1-(o.a!=0),r2-(o.b!=0)); oc.push_back(c); tot+=c; }
    uniform_int_distribution<uint64_t> dist(0,tot-1); uint64_t pick=dist(gen); size_t ch=0;
    while(pick>=oc[ch]){ pick-=oc[ch]; ch++; }
    c1[idx]=opt[ch].a; c2[idx]=opt[ch].b; r1-=(opt[ch].a!=0); r2-=(opt[ch].b!=0);
  }
  return true;
}
double inf_norm(const vector<double>& v){ double m=0; for(double x:v) m=max(m,fabs(x)); return m; }
}

int main(int argc, char* argv[]){
  cmdline::parser p;
  p.add<uint32_t>("m",'m',"",true,0); p.add<uint32_t>("d",'d',"",true,0);
  p.add<uint32_t>("h",'h',"",true,0); p.add<double>("stddev",'\0',"",false,1);
  p.add<double>("q",'q',"",false,2048); p.add<double>("rhf",'\0',"",false,1.05);
  p.add<uint32_t>("w1",'\0',"",true,0); p.add<int>("r1",'\0',"",true,0);
  p.add<int>("Rlsh",'\0',"level-1 LSH repetitions",true,0);
  p.add<uint32_t>("instances",'\0',"",false,4000); p.add<uint32_t>("pairs",'\0',"",false,200);
  p.add<uint64_t>("seed",'\0',"",false,12345);
  p.parse_check(argc,argv);
  auto m=p.get<uint32_t>("m"); auto d=p.get<uint32_t>("d"); auto h=p.get<uint32_t>("h");
  double stddev=p.get<double>("stddev"), q0=p.get<double>("q"), rhf=p.get<double>("rhf");
  auto w1=p.get<uint32_t>("w1"); int r1=p.get<int>("r1"); int Rlsh=p.get<int>("Rlsh");
  auto instances=p.get<uint32_t>("instances"); auto pairs=p.get<uint32_t>("pairs");
  uint64_t seed=p.get<uint64_t>("seed");

  vector<double> q(m);
  for(uint32_t i=0;i<m;i++) q[m-i-1]=q0*pow(rhf,2*i);
  double ell0=6*stddev, ell1=ell0, block=2*ell0;
  // bottom dom over all m coords: q[k] for proj-out (k<m-r1), ell1 for search (last r1)
  vector<double> dom(m); vector<int> n(m); vector<double> bw(m);
  for(uint32_t k=0;k<m;k++){
    dom[k] = (k < m-(uint32_t)r1) ? q[k] : ell1;
    n[k]=max(1,(int)floor(dom[k]/block)); bw[k]=dom[k]/n[k];
  }

  double sum_adm=0, sum_coll=0, sum_admcoll=0; uint64_t tot=0;
  mt19937_64 master(seed); uniform_int_distribution<uint64_t> sd;
  for(uint32_t inst=0; inst<instances; inst++){
    matrix M,B; secret s; vector<double> e;
    gen_noisy_instance(m,d,h,stddev,q,M,B,s,e,sd(master));
    auto Mt=transpose(M);
    mt19937_64 pg(sd(master));
    for(uint32_t t=0;t<pairs;t++){
      secret c1,c2;
      if(!sample_target_level1_pair(s,w1,pg,c1,c2)) continue;
      auto p1=babaiNP(matmul(Mt,c1),B,m);
      auto p2=babaiNP(matmul(Mt,c2),B,m);
      vector<double> diff(m); for(uint32_t k=0;k<m;k++) diff[k]=p1[k]-p2[k];
      double adm = (inf_norm(diff)<=ell0) ? 1.0 : 0.0;
      double pc=1.0;
      for(uint32_t k=0;k<m;k++) if(n[k]>1) pc*=max(0.0,1.0-fabs(diff[k])/bw[k]);
      double coll = 1.0-pow(1.0-pc, Rlsh);
      sum_adm+=adm; sum_coll+=coll; sum_admcoll+=adm*coll; tot++;
    }
  }
  double Eadm=sum_adm/tot, Ecoll=sum_coll/tot, Eadmcoll=sum_admcoll/tot;
  cout<<"BottomExp q="<<q0<<" r1="<<r1<<" Rlsh="<<Rlsh
      <<" E_adm="<<Eadm<<" E_coll="<<Ecoll
      <<" E_adm_times_coll="<<Eadmcoll
      <<" marginal_product="<<Eadm*Ecoll
      <<" ratio_true_over_product="<<(Eadm*Ecoll>0?Eadmcoll/(Eadm*Ecoll):0)
      <<" total="<<tot<<endl;
  return 0;
}

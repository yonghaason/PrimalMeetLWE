// Standalone experiment for Hypothesis 3 ("둘째 원소가 box를 공짜로 얻는가").
// Measures, over many instances, for a target lv-1 rep pair (s1,s2):
//   Pr[box1] = Pr[ inf_norm([M s1] over r1 coords) <= ell1 ]
//   rho_box  = Pr[ box2 | box1 ]
// and the per-coordinate |[M s]| (should ~ e), to compare with the closed form
//   rho_box ~= prod_j (1 - E|[Ms]_j| / (2 ell1)).
#include "functions.h"
#include "cmdline.h"
#include <iostream>
#include <iomanip>
#include <random>
#include <functional>
#include <cmath>
using namespace std;

namespace {
secret negate_secret(const secret& a){ secret c(a.size()); for(size_t i=0;i<a.size();i++) c[i]=-a[i]; return c; }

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
  p.add<uint32_t>("m",'m',"",true,0);
  p.add<uint32_t>("d",'d',"",true,0);
  p.add<uint32_t>("h",'h',"",true,0);
  p.add<double>("stddev",'\0',"",false,1);
  p.add<double>("q",'q',"",false,2048);
  p.add<double>("rhf",'\0',"",false,1.05);
  p.add<uint32_t>("w1",'\0',"",true,0);
  p.add<int>("r1",'\0',"level-1 projection dim",true,0);
  p.add<uint32_t>("instances",'\0',"",false,2000);
  p.add<uint32_t>("pairs",'\0',"pairs per instance",false,500);
  p.add<uint64_t>("seed",'\0',"",false,12345);
  p.parse_check(argc,argv);

  auto m=p.get<uint32_t>("m"); auto d=p.get<uint32_t>("d"); auto h=p.get<uint32_t>("h");
  double stddev=p.get<double>("stddev"), q0=p.get<double>("q"), rhf=p.get<double>("rhf");
  auto w1=p.get<uint32_t>("w1"); int r1=p.get<int>("r1");
  auto instances=p.get<uint32_t>("instances"); auto pairs=p.get<uint32_t>("pairs");
  uint64_t seed=p.get<uint64_t>("seed");

  vector<double> q(m);
  for(uint32_t i=0;i<m;i++) q[m-i-1]=q0*pow(rhf,2*i);
  double ell1=6*stddev;

  uint64_t box1=0, boxboth=0, total=0;
  // per-coord |[Ms]| accumulation over the r1 projected coords (index 0..r1-1 of the residual)
  vector<double> abs_ms_sum(r1,0.0); uint64_t ms_n=0;
  double box1_marg2=0; // Pr[box2] marginal for sanity

  mt19937_64 master(seed);
  uniform_int_distribution<uint64_t> sd;
  for(uint32_t inst=0; inst<instances; inst++){
    matrix M,B; secret s; vector<double> e;
    gen_noisy_instance(m,d,h,stddev,q,M,B,s,e,sd(master));
    auto Mt=transpose(M);
    // [M s] residual (should ~ e), record per-coord abs over r1 coords
    {
      auto ms=babaiNP(matmul(Mt,s),B,r1);
      for(int j=0;j<r1 && j<(int)ms.size();j++) abs_ms_sum[j]+=fabs(ms[j]);
      ms_n++;
    }
    mt19937_64 pg(sd(master));
    for(uint32_t t=0;t<pairs;t++){
      secret c1,c2;
      if(!sample_target_level1_pair(s,w1,pg,c1,c2)) continue;
      auto p1=babaiNP(matmul(Mt,c1),B,r1);
      auto p2=babaiNP(matmul(Mt,c2),B,r1);
      bool b1=inf_norm(p1)<=ell1, b2=inf_norm(p2)<=ell1;
      total++; if(b1) box1++; if(b1&&b2) boxboth++; if(b2) box1_marg2++;
    }
  }
  double pr_box1=(double)box1/total;
  double rho_box=box1? (double)boxboth/box1 : 0.0;
  // closed-form rho_box = prod_j (1 - E|[Ms]_j|/(2 ell1)), capped per coord
  double cf_rho_box=1.0, mean_abs=0;
  for(int j=0;j<r1;j++){ double em=abs_ms_sum[j]/ms_n; mean_abs+=em; cf_rho_box*=max(0.0,1.0-em/(2*ell1)); }
  mean_abs/=r1;
  cout<<"BoxExp"
      <<" q="<<q0<<" r1="<<r1
      <<" pr_box1="<<pr_box1
      <<" rho_box="<<rho_box
      <<" pr_box2_marg="<<box1_marg2/total
      <<" cf_rho_box="<<cf_rho_box
      <<" mean_abs_ms="<<mean_abs
      <<" ell1="<<ell1
      <<" total="<<total<<" box1_cnt="<<box1<<" boxboth="<<boxboth
      <<endl;
  return 0;
}

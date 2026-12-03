// Experimental exact anode-level coefficient aggregation.
// Within each original (m_U,m_V) strip-window group, accumulate the
// signed basis coefficients on (wire,r,D,tau) nodes at each output edge.
// D is stored BEFORE strip-offset subtraction; one histogram serves
// all strips of a plane. No birth-time rounding or new spatial model.
// Link in place of kernel_eval.cc ONLY for an experimental target.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <unordered_map>
#include <vector>
extern "C" int kernel_eval(
    const float* K,const double* KP,int nbasisAll,int nwire,int nr,int nD,int ntau,
    const int* bidx,int nb,const double* tau,int ncl,const double* C,const int* wk,
    const int* jr,const double* fr,const int* jdU,const double* fdU,const int* jdV,const double* fdV,
    const double* tcl,int nO,const int* offs,int dsub,int nE,const double* edges,double dt,double* ion,double* ele){
  if(nb<1||nb>6||ntau<2)return 1;
  const long sW=long(nr)*nD*ntau,sR=long(nD)*ntau,sS=long(nwire)*sW,sB=2*sS;
  const long pW=long(nr)*nD,pS=long(nwire)*pW,pB=2*pS;
  const int bins=nE-1;
  using Coef=std::array<double,6>;
  using Hist=std::unordered_map<long,Coef>;
  struct Spatial{long node;double weight;};
  struct Temporal{int j=-1;double f=0;};
  std::vector<std::array<Spatial,4>> space(ncl);
  std::vector<Temporal> t(ncl);
  std::vector<double> prev(nO),cur(nO);
  std::vector<Hist> prompt(bins);
  Hist hist;
  auto add=[&](Hist& h,long key,const double* coef,double w){
    if(w==0.)return;
    auto& a=h.try_emplace(key,Coef{}).first->second;
    for(int b=0;b<nb;++b)a[b]+=coef[b]*w;
  };
  for(int si=0;si<2;++si){
    const int* jd=si?jdV:jdU;const double* fd=si?fdV:fdU;
    std::fill(prev.begin(),prev.end(),0.);
    for(auto& h:prompt)h.clear();
    for(int c=0;c<ncl;++c){
      for(int oi=0;oi<nO;++oi){
        const int d0=jd[c]-dsub*offs[oi];
        if(d0<0||d0+1>=nD)return 1;
      }
      int i=0;
      for(int dr=0;dr<2;++dr)for(int dd=0;dd<2;++dd){
        const long key=(long(wk[c])*nr+jr[c]+dr)*nD+jd[c]+dd;
        const double w=(dr?fr[c]:1-fr[c])*(dd?fd[c]:1-fd[c]);
        space[c][i++]={key,w};
      }
      const int bin=int(std::floor(tcl[c]/dt));
      if(bin>=0&&bin<bins)for(const auto& s:space[c])add(prompt[bin],s.node,C+long(c)*nb,s.weight);
    }
    for(int e=0;e<nE;++e){
      hist.clear();
      // Temporal interpolation is evaluated at the exact shifted edge,
      // even on the frozen nonuniform tau grid.
      for(int c=0;c<ncl;++c){
        const double x=edges[e]-tcl[c];const double* coef=C+long(c)*nb;
        if(x<tau[0])continue;
        if(x>=tau[ntau-1]){
          for(const auto& s:space[c])add(hist,s.node*ntau+ntau-1,coef,s.weight);
          continue;
        }
        const int j=int(std::upper_bound(tau,tau+ntau,x)-tau)-1;
        const double f=(x-tau[j])/(tau[j+1]-tau[j]);
        for(const auto& s:space[c]){
          add(hist,s.node*ntau+j,coef,s.weight*(1-f));
          add(hist,s.node*ntau+j+1,coef,s.weight*f);
        }
      }
      std::fill(cur.begin(),cur.end(),0.);
      // Contract each occupied node with all physical strips in the window.
      // Node key includes the anode. The offset moves only the D index.
      for(const auto& [key,a]:hist){
        for(int oi=0;oi<nO;++oi){
          const long base=si*sS+key-long(dsub)*offs[oi]*ntau;
          double z=0.;for(int b=0;b<nb;++b)z+=a[b]*double(K[long(bidx[b])*sB+base]);
          cur[oi]+=z;
        }
      }
      if(e>0)for(int oi=0;oi<nO;++oi)ion[(long(e-1)*2+si)*nO+oi]+=cur[oi]-prev[oi];
      prev.swap(cur);
    }
    for(int bin=0;bin<bins;++bin)for(const auto& [key,a]:prompt[bin]){
      for(int oi=0;oi<nO;++oi){
        const long base=si*pS+key-long(dsub)*offs[oi];
        double z=0.;for(int b=0;b<nb;++b)z+=a[b]*KP[long(bidx[b])*pB+base];
        ele[(long(bin)*2+si)*nO+oi]+=z;
      }
    }
  }
  return 0;
}

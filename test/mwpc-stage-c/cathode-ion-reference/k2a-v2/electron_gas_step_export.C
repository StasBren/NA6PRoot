// Read-only diagnostic of positive-deposit gas steps, without a raw/kept
// track-ID join. Output per event/chamber/original-track group.
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <map>
#include <algorithm>
#include <tuple>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include <limits>
void electron_gas_step_export(const char* input,const char* output) {
  TFile f(input,"READ");
  if(f.IsZombie())throw std::runtime_error("missing ROOT file");
  auto* t=dynamic_cast<TTree*>(f.Get("gasStepsMuonSpec"));
  auto* hits=dynamic_cast<TTree*>(f.Get("hitsMuonSpec"));
  if(!t||!hits||hits->GetEntries()!=147)throw std::runtime_error("tree/event census");
  TTreeReader rd(t);
  TTreeReaderValue<int> ev(rd,"event"),det(rd,"detID"),track(rd,"trackID");
  TTreeReaderValue<double> u(rd,"u_mm"),v(rd,"v_mm"),w(rd,"w_mm"),edep(rd,"edep_GeV");
  struct Agg {
    long long n=0,nout=0;
    double e=0,first=0,largest=0,emin=std::numeric_limits<double>::infinity(),emax=0;
    double su=0,sv=0,sw=0,suu=0,svv=0,sww=0;
  };
  std::map<std::tuple<int,int,int>,Agg> a;
  long long nr=0;
  while(rd.Next()) {
    if(*ev<0||*ev>=147||*det<0||*track<0||!std::isfinite(*u)||!std::isfinite(*v)||!std::isfinite(*w)||!std::isfinite(*edep)||*edep<=0.)
      throw std::runtime_error("invalid step row");
    auto& g=a[{*ev,*det,*track}];
    const double E=*edep*1e9;
    if(g.n==0)g.first=E;
    ++g.n;++nr;g.e+=E;g.largest=std::max(g.largest,E);
    g.emin=std::min(g.emin,E);g.emax=std::max(g.emax,E);
    if(std::abs(*v)>3.001)++g.nout;
    g.su+=E*(*u);g.sv+=E*(*v);g.sw+=E*(*w);
    g.suu+=E*(*u)*(*u);g.svv+=E*(*v)*(*v);g.sww+=E*(*w)*(*w);
  }
  if(nr!=t->GetEntries())throw std::runtime_error("step reader incomplete");
  std::ofstream o(output);if(!o)throw std::runtime_error("output");
  o<<std::setprecision(17)<<"event,det_id,raw_track_id,steps,edep_eV,first_positive_step_eV,max_step_eV,min_step_eV,outside_v_steps,u_mean_mm,v_mean_mm,w_mean_mm,u_rms_mm,v_rms_mm,w_rms_mm\n";
  for(const auto& kv:a) {
    const auto [event,d,tr]=kv.first;const auto& g=kv.second;
    double mu=g.su/g.e,mv=g.sv/g.e,mw=g.sw/g.e;
    o<<event<<","<<d<<","<<tr<<","<<g.n<<","<<g.e<<","<<g.first<<","<<g.largest<<","<<g.emin<<","<<g.nout<<","<<mu<<","<<mv<<","<<mw<<","
     <<std::sqrt(std::max(0.,g.suu/g.e-mu*mu))<<","<<std::sqrt(std::max(0.,g.svv/g.e-mv*mv))<<","<<std::sqrt(std::max(0.,g.sww/g.e-mw*mw))<<"\n";
  }
  if(!o)throw std::runtime_error("write failure");
  std::cout<<"GAS_STEP_EXPORT_COMPLETE rows="<<nr<<" groups="<<a.size()<<std::endl;
}

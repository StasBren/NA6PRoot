// Independent electron momentum-guard probe ONLY. Copied traced reference; lower e± momentum guard from 1 to 0.05 MeV/c. No production use or claim of validity.
// Independent primary-ionization reference only; add actual Heed muon tracks.
// Keep same chord guards and existing hadron/electron physics as mixed v2.
// V2 candidate: add e-/e+ TrackHeed source, retain v1 hadron settings.
// Electron entrance momentum >=1 MeV/c is an exploratory domain guard, not a validated threshold.
// No microscopic avalanches: output real conduction starts for 2100V LUT.
// Straight chord at entrance momentum, not a step-by-step Geant4 replay.
#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
namespace {
std::vector<std::string> split(std::string s) {
  if(!s.empty()&&s.back()=='\r')s.pop_back();
  std::vector<std::string> f;std::stringstream ss(s);std::string x;
  while(std::getline(ss,x,','))f.push_back(x);return f;
}
std::unique_ptr<Garfield::RandomEngineRoot> engine;
void seed(unsigned x){engine=std::make_unique<Garfield::RandomEngineRoot>(x);Garfield::Random::SetEngine(*engine);}
struct Primary {int cluster,k;double du,v,w,t;};
struct Cluster {int n,kept;double u,v,w,t,en,s;};
using Clock=std::chrono::steady_clock;
double ms(Clock::time_point a){return std::chrono::duration<double,std::milli>(Clock::now()-a).count();}
}
int main(int argc,char** argv) {
  try {
    if(argc!=5)throw std::runtime_error("usage: JOBS.csv PRIMARIES.csv STATUS.csv CLUSTERS.csv");
    std::ifstream in(argv[1]);std::ofstream prim(argv[2]),status(argv[3]),clusters(argv[4]);
    if(!in||!prim||!status||!clusters)throw std::runtime_error("input/output open failure");
    std::string l;std::getline(in,l);auto header=split(l);
    if(header!=std::vector<std::string>{"id","pdg","p_GeV","u0","v0","w0","u1","v1","w1","seed"})
      throw std::runtime_error("wrong job schema");
    prim<<std::setprecision(17)<<"id,primary,cluster,k0,du0_mm,v0_mm,w0_mm,t0_ns\n";
    status<<std::setprecision(17)<<"id,status,clusters,reported_electrons,kept_electrons,outside_gas,inside_wire,heed_compute_ms,heed_write_ms\n";
    clusters<<std::setprecision(17)<<"id,cluster,n_original,n_kept,u_mm,v_mm,w_mm,t_ns,energy_transfer_eV,along_chord_mm\n";
    const std::map<int,std::string> names={{13,"mu-"},{-13,"mu+"},{11,"e-"},{-11,"e+"},{211,"pi+"},{-211,"pi-"},{321,"K+"},{-321,"K-"},{2212,"p"},{-2212,"pbar"},{1000010020,"d"},{1000020040,"alpha"}};
    seed(202612037);
    Garfield::MediumMagboltz gas;gas.SetComposition("ar",70.,"co2",30.);
    gas.SetTemperature(293.15);gas.SetPressure(760.);gas.SetMaxElectronEnergy(200.);gas.Initialise(false);
    int nj=0;
    while(std::getline(in,l)){
      if(l.empty())continue;const auto begin=Clock::now();auto f=split(l);
      if(f.size()!=10)throw std::runtime_error("bad job row");
      const auto id=f[0];const int pdg=std::stoi(f[1]);const double p=std::stod(f[2]);
      // Flush both streams before each marker; stdout and stderr must be redirected to the same log.
      std::cout.flush();
      std::cerr<<std::setprecision(17)<<"HEED_JOB_BEGIN "<<id<<" "<<pdg<<" "<<p<<std::endl;
      std::array<double,3> a{},b{},d{};
      for(int j=0;j<3;++j){a[j]=.1*std::stod(f[3+j]);b[j]=.1*std::stod(f[6+j]);d[j]=b[j]-a[j];}
      double L=std::hypot(d[0],d[1],d[2]);auto name=names.find(pdg);
      auto bad=[&](const char* reason){status<<id<<","<<reason<<",0,0,0,0,0,"<<ms(begin)<<",0\n";};
      if(name==names.end()){bad("UNSUPPORTED_PDG");continue;}
      const double minP=std::abs(pdg)==11 ? .00005 : .03;
      if(!(p>=minP&&L>.005&&L<10.&&std::abs(a[1])<=.300001&&std::abs(b[1])<=.300001)){bad("OUTSIDE_HEED_SOURCE_DOMAIN");continue;}
      for(auto& q:d)q/=L;
      const double margin=std::min(1.e-4,L*.1);
      const double vs=a[1]+margin*d[1];
      if(std::abs(vs)>=.3){bad("ENTRY_NOT_INSIDE_GAS");continue;}
      const double U=std::max(1.,std::max(std::abs(a[0]),std::abs(b[0]))+.2);
      const double W=std::max(1.,std::max(std::abs(a[2]),std::abs(b[2]))+.2);
      seed(std::stoul(f[9]));
      Garfield::ComponentConstant field;field.SetArea(-U,-.3,-W,U,.3,W);
      field.SetMedium(&gas);field.SetElectricField(0.,1.,0.);
      Garfield::Sensor sensor;sensor.AddComponent(&field);sensor.SetArea(-U,-.3,-W,U,.3,W);
      Garfield::TrackHeed heed;heed.SetSensor(&sensor);heed.SetParticle(name->second);
      heed.SetMomentum(p*1.e9);heed.EnableDeltaElectronTransport();
      if(!heed.NewTrack(a[0]+margin*d[0],vs,a[2]+margin*d[2],0.,d[0],d[1],d[2])){
        bad("HEED_NEWTRACK_FAILED");continue;
      }
      std::vector<Primary> v;std::vector<Cluster> marks;long long reported=0,og=0,iw=0;
      int nc=0,cl=0;double x,y,z,t,en,extra;bool failed=false;
      while(heed.GetCluster(x,y,z,t,nc,en,extra)){
        const double s=(x-a[0])*d[0]+(y-a[1])*d[1]+(z-a[2])*d[2];
        if(s<-.0005||s>L+.0005)continue;
        if(nc<0||reported+nc>2000000||cl>=100000){failed=true;break;}
        reported+=nc;
        const auto keptBefore=v.size();
        for(int j=0;j<nc;++j){
          double u,h,w,ti,E,dx,dy,dz;
          if(!heed.GetElectron(j,u,h,w,ti,E,dx,dy,dz)){failed=true;break;}
          if(!std::isfinite(u)||!std::isfinite(h)||!std::isfinite(w)||!std::isfinite(ti)||ti<0){failed=true;break;}
          if(std::abs(h)>=.3){++og;continue;}
          int k=int(std::nearbyint(u/.3));
          if(std::hypot(u-k*.3,h)<=.0015){++iw;continue;}
          v.push_back({cl,k,10.*u-3.*k,10.*h,10.*w,ti});
        }
        if(failed)break;
        marks.push_back({nc,static_cast<int>(v.size()-keptBefore),10*x,10*y,10*z,t,en,10*s});
        ++cl;
      }
      if(failed){bad("HEED_INCOMPLETE");continue;}
      if(reported!=static_cast<long long>(v.size())+og+iw)throw std::runtime_error("electron census mismatch");
      const double compute_ms=ms(begin);
      const auto writeBegin=Clock::now();
      for(std::size_t i=0;i<v.size();++i){
        const auto& q=v[i];prim<<id<<","<<i<<","<<q.cluster<<","<<q.k<<","<<q.du<<","<<q.v<<","<<q.w<<","<<q.t<<"\n";
      }
      for(std::size_t i=0;i<marks.size();++i){const auto& c=marks[i];
        clusters<<id<<","<<i<<","<<c.n<<","<<c.kept<<","<<c.u<<","<<c.v<<","<<c.w<<","<<c.t<<","<<c.en<<","<<c.s<<"\n";}
      status<<id<<",HEED_COMPLETE,"<<cl<<","<<reported<<","<<v.size()<<","<<og<<","<<iw<<","<<compute_ms<<","<<ms(writeBegin)<<"\n";
      if(++nj%100==0){prim.flush();status.flush();clusters.flush();std::cout<<"Heed completed "<<nj<<std::endl;}
    }
    if(!prim||!status||!clusters)throw std::runtime_error("output write failed");
    std::cout.flush();std::cerr<<"HEED_JOB_END_ALL"<<std::endl;
    std::cout<<"PASS native mixed Heed source; inspect per-crossing statuses"<<std::endl;
    return 0;
  }catch(const std::exception& e){std::cerr<<"MIXED HEED ERROR: "<<e.what()<<std::endl;return 2;}
}

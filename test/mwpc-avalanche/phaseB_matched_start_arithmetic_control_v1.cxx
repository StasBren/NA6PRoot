// Matched-start implementation diagnostic: independent geometry-arithmetic and initial RNG controls.
// Separate executable; original pilot and historical generator unchanged.
// No K2A, S0, electronics, or space-charge calculation here.
// Exact per-electron/nearest-birth-wire moments and bounded ion reservoirs.
// No primary-ionisation generation; read matched conduction starts from CSV.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <chrono>
#include <stdexcept>
#include <string>
#include <vector>
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"

namespace {
constexpr double pitch=.3, gap=.3, radius=.0015, pi=3.14159265358979323846;
constexpr double efc=1.602176634e-4;
constexpr std::size_t reservoir=64;
using U64=std::uint64_t;
struct Electron {double u,v,w,t; int cluster;};
struct Birth {double u,v,w,t;};
struct Cloud {
  U64 n=0;
  double su=0,sw=0,st=0,st2=0,slr=0,c1=0,s1=0,c2=0,s2=0,a=0;
  double rmin=1.e99,rmax=0;
  std::vector<Birth> sample;
  void add(double u,double v,double w,double t,int k,std::mt19937_64& rng) {
    const double du=u-k*pitch, r=1.e4*std::hypot(du,v), th=std::atan2(v,du);
    if(!std::isfinite(r)||r<=0||!std::isfinite(t))
      throw std::runtime_error("invalid ion birth");
    ++n; su+=10*u;sw+=10*w;st+=t;st2+=t*t;slr+=std::log(r);
    c1+=std::cos(th);s1+=std::sin(th);c2+=std::cos(2*th);s2+=std::sin(2*th);
    a+=(v>0)-(v<0);rmin=std::min(rmin,r);rmax=std::max(rmax,r);
    Birth b{u,v,w,t};
    if(sample.size()<reservoir)sample.push_back(b);
    else {
      const auto j=std::uniform_int_distribution<U64>(0,n-1)(rng);
      if(j<reservoir)sample[static_cast<std::size_t>(j)]=b;
    }
  }
};
struct Census {
  std::map<int,Cloud> clouds;
  std::mt19937_64 rng;
  explicit Census(U64 seed):rng(seed){}
};
Census* active=nullptr;
std::unique_ptr<Garfield::RandomEngineRoot> engine;
void seedGarfield(unsigned n) {
  engine=std::make_unique<Garfield::RandomEngineRoot>(n);
  Garfield::Random::SetEngine(*engine);
}
void ion(double u,double v,double w,double t,int,int,Garfield::Medium*) {
  if(!active)return;
  int k=int(std::nearbyint(u/pitch));
  active->clouds[k].add(u,v,w,t,k,active->rng);
}
void need(bool ok,const std::string& msg) {
  if(!ok)throw std::runtime_error(msg);
}
}

int main(int argc,char** argv) {
  try {
    need(argc==4,"Usage: START_JOBS.csv FRESH_OUTPUT_DIR MODE (baseline|geometry|init|both)");
    const std::string mode=argv[3];
    need(mode=="baseline"||mode=="geometry"||mode=="init"||mode=="both","invalid mode");
    const bool historicalGeom=mode=="geometry"||mode=="both";
    const bool historicalInit=mode=="init"||mode=="both";
    const double fieldPitch=historicalGeom?.1*3.:pitch;
    const double fieldHalf=historicalGeom?4.5*fieldPitch:1.35;
    std::cout<<std::setprecision(17)<<"MODE="<<mode<<" pitch_cm="<<fieldPitch<<" half_cm="<<fieldHalf
             <<" explicit_preinit_seed="<<!historicalInit<<std::endl;
    std::ifstream in(argv[1]);need(bool(in),"input open");
    const std::filesystem::path out=argv[2];
    need(!std::filesystem::exists(out),"no overwrite");
    std::string line;std::getline(in,line);
    if(!line.empty()&&line.back()=='\r')line.pop_back();
    need(line=="id,du0_mm,v0_mm,seed","job header");
    std::filesystem::create_directories(out);
    auto make=[&](const std::string& n){
      std::ofstream f(out/n);need(bool(f),"output open");
      f<<std::setprecision(17);return f;
    };
    auto st=make("status.csv"),mom=make("clouds.csv"),birth=make("reservoir.csv");
    st<<"id,ok,ne,ni,callback_births,collected,other_endpoints,n_clouds,compute_ms,attached_noncollected,other_noncollected\n";
    mom<<"id,dk,N_fC,dw_mm,delay_ns,t_rms_ns,r_eff_um,C1,S1,C2,S2,A,r_min_um,r_max_um\n";
    birth<<"id,dk,u_mm,v_mm,w_mm,t_ns,birth_weight\n";
    if(!historicalInit)seedGarfield(202612040);
    Garfield::MediumMagboltz gas;gas.SetComposition("ar",70.,"co2",30.);
    gas.SetTemperature(293.15);gas.SetPressure(760.);
    gas.SetMaxElectronEnergy(200.);gas.Initialise(false);
    gas.EnablePenningTransfer(.57,0.,"ar");
    Garfield::ComponentAnalyticField field;field.SetMedium(&gas);
    for(int k=-4;k<=4;++k)field.AddWire(k*fieldPitch,0.,.003,2100.,"anode");
    field.AddPlaneY(-gap,0.,"cathode_minus");field.AddPlaneY(gap,0.,"cathode_plus");
    field.SetMagneticField(0.,0.,0.);
    Garfield::Sensor sensor;sensor.AddComponent(&field);sensor.SetArea(-fieldHalf,-gap,-5.,fieldHalf,gap,5.);
    std::set<std::string> ids;
    std::size_t done=0,failures=0;
    while(std::getline(in,line)){
      if(line.empty())continue;
      if(line.back()=='\r')line.pop_back();
      std::stringstream ss(line);std::string id,x,y,seedstr,extra;
      need(bool(std::getline(ss,id,','))&&bool(std::getline(ss,x,','))&&bool(std::getline(ss,y,','))&&bool(std::getline(ss,seedstr,','))&&!std::getline(ss,extra,','),"bad job");
      need(!id.empty()&&ids.insert(id).second,"duplicate or empty id");
      const double u=.1*std::stod(x),v=.1*std::stod(y);const unsigned seed=std::stoul(seedstr);
      need(std::isfinite(u)&&std::isfinite(v)&&std::abs(u)<=.15&&std::abs(v)<gap&&std::hypot(u,v)>radius&&seed>0,"invalid gas start: "+id);
      seedGarfield(seed);
      Garfield::AvalancheMicroscopic av(&sensor);av.DisableAvalancheSizeLimit();
      Census census(U64(seed)+0x9e3779b97f4a7c15ULL);
      active=&census;av.SetUserHandleIonisation(ion);
      const auto t0=std::chrono::steady_clock::now();
      const bool ok=av.AvalancheElectron(u,v,0.,0.,.1,0.,0.,0.);
      active=nullptr;
      int ne=0,ni=0;av.GetAvalancheSize(ne,ni);
      need(ne>=0&&ni>=0,"counter overflow");
      U64 collected=0,other=0,total=0,attached=0;
      for(std::size_t i=0;i<av.GetNumberOfElectronEndpoints();++i){
        double x0,y0,z0,tstart,E0,x1,y1,z1,t1,E1;int status;
        av.GetElectronEndpoint(i,x0,y0,z0,tstart,E0,x1,y1,z1,t1,E1,status);
        int k=int(std::nearbyint(x1/pitch));
        if(std::hypot(x1-k*pitch,y1)<1.5*radius&&k>=-4&&k<=4)++collected;
        else {++other;if(status==-7)++attached;}
      }
      for(const auto& item:census.clouds)total+=item.second.n;
      const double elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
      need(ni==0||total>0,"missing ion callback");
      if(ok)for(const auto& item:census.clouds){
        int k=item.first;const auto& c=item.second;double n=c.n,tm=c.st/n;
        mom<<id<<","<<k<<","<<n*efc<<","<<c.sw/n<<","<<tm<<","<<std::sqrt(std::max(0.,c.st2/n-tm*tm))
           <<","<<std::exp(c.slr/n)<<","<<c.c1/n<<","<<c.s1/n<<","<<c.c2/n<<","<<c.s2/n<<","<<c.a/n<<","<<c.rmin<<","<<c.rmax<<"\n";
        for(const auto& b:c.sample)birth<<id<<","<<k<<","<<10*b.u<<","<<10*b.v<<","<<10*b.w<<","<<b.t<<","<<n/c.sample.size()<<"\n";
      }
      st<<id<<","<<ok<<","<<ne<<","<<ni<<","<<total<<","<<collected<<","<<other<<","<<census.clouds.size()<<","<<elapsed<<","<<attached<<","<<other-attached<<"\n";
      if(!ok)++failures;
      st.flush();mom.flush();birth.flush();
      std::cout<<"sample "<<++done<<" "<<id<<" ok="<<ok<<" ions="<<total<<" ms="<<elapsed<<std::endl;
    }
    need(done>0&&bool(st)&&bool(mom)&&bool(birth),"empty or failed output");
    auto summary=make("summary.txt");
    summary<<"jobs="<<done<<"\nfailed="<<failures<<"\nstatus="<<(failures?"COMPLETED_WITH_FAILURES":"COMPLETE_MATCHED_START_PILOT")<<"\n";
    summary.flush();need(bool(summary),"summary write failed");
    std::cout<<"COMPLETE matched-start pilot jobs="<<done<<" failed="<<failures<<std::endl;
    return 0;
  }catch(const std::exception& e){active=nullptr;std::cerr<<"MATCHED START ERROR: "<<e.what()<<std::endl;return 2;}
}

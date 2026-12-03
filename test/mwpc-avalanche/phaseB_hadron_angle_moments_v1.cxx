// Isolated bounded fixed-field Heed -> microscopic source pilot, 2100 V.
// No K2A, S0, electronics, or space-charge calculation here.
// Exact per-simulated-primary/nearest-birth-wire moments, weighted sampling
// of true Heed conduction electrons, bounded independent ion reservoirs.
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
    need(argc==7,"Usage: particle p_GeV theta_deg seed sample_budget OUTPUT_DIR");
    const std::string particle=argv[1];
    const double momentum=std::stod(argv[2]),theta=std::stod(argv[3]);
    const unsigned seed=std::stoul(argv[4]);
    const int budget=std::stoi(argv[5]);
    const std::filesystem::path out=argv[6];
    need((particle=="mu-"||particle=="p"||particle=="pbar"||particle=="d"||particle=="alpha")
         && momentum>0 && momentum<=20 && theta>=0 && theta<=70 &&
         seed>0 && budget>=8 && budget<=512,"invalid parameters");
    need(!std::filesystem::exists(out),"no overwrite");
    std::filesystem::create_directories(out);
    auto make=[&](const std::string& n) {
      std::ofstream f(out/n);need(bool(f),"cannot open "+n);
      f<<std::setprecision(17);return f;
    };
    auto starts=make("primaries.csv"), clusters=make("clusters.csv"),
         seeds=make("sampled_avalanches.csv"), moments=make("birth_moments.csv"),
         births=make("birth_reservoir.csv"), endpoints=make("endpoint_wires.csv");
    starts<<"primary,cluster,u_mm,v_mm,w_mm,t_ns,seed_stratum,eligible\n";
    clusters<<"cluster,u_mm,v_mm,w_mm,t_ns,conduction_electrons,energy_transfer_eV\n";
    seeds<<"primary,cluster,seed_stratum,stratum_N,stratum_m,primary_weight,garfield_seed,ok,ne,ni,callback_births,collected,other_endpoints\n";
    moments<<"primary,wire,births_exact,primary_weight,N_fC,u_mean_mm,w_mean_mm,t_ns,t_rms_ns,r_eff_um,C1,S1,C2,S2,A,r_min_um,r_max_um\n";
    births<<"primary,wire,u_mm,v_mm,w_mm,t_ns,birth_weight,primary_weight\n";
    endpoints<<"primary,wire,collected,primary_weight\n";
    seedGarfield(seed);
    Garfield::MediumMagboltz gas;
    gas.SetComposition("ar",70., "co2",30.);
    gas.SetTemperature(293.15);gas.SetPressure(760.);
    gas.SetMaxElectronEnergy(200.);gas.Initialise(false);
    gas.EnablePenningTransfer(.57,0.,"ar");
    // Independent uniform placeholder field for Heed medium lookup.
    // At v=0 the nominal straight chord passes u=0.3 mm, not a wire.
    Garfield::ComponentConstant source;
    source.SetArea(-1.35,-gap,-5.,1.35,gap,5.);
    source.SetMedium(&gas);source.SetElectricField(0.,1.,0.);
    Garfield::Sensor hs;
    hs.AddComponent(&source);hs.SetArea(-1.35,-gap,-5.,1.35,gap,5.);
    Garfield::TrackHeed heed;
    heed.SetSensor(&hs);heed.SetParticle(particle);heed.SetMomentum(momentum*1.e9);
    heed.EnableDeltaElectronTransport();
    const double th=theta*pi/180.,v0=gap-1.e-4,u0=.03-v0*std::tan(th);
    need(heed.NewTrack(u0,v0,0.,0.,std::sin(th),-std::cos(th),0.),
         "Heed NewTrack failed");
    std::vector<Electron> e;
    std::map<int,std::vector<std::size_t>> strata;
    int nc=0,ncluster=0;U64 reported=0,insideWire=0,outsideGas=0,failed=0;
    double x,y,z,t,ec,extra;
    while(heed.GetCluster(x,y,z,t,nc,ec,extra)) {
      need(nc>=0 && reported+U64(nc)<=2000000,"Heed population safety bound");
      clusters<<ncluster<<","<<10*x<<","<<10*y<<","<<10*z<<","<<t<<","<<nc<<","<<ec<<"\n";
      reported+=nc;
      for(int j=0;j<nc;++j) {
        Electron v{};double en,dx,dy,dz;v.cluster=ncluster;
        if(!heed.GetElectron(j,v.u,v.v,v.w,v.t,en,dx,dy,dz)){++failed;continue;}
        need(std::isfinite(v.u)&&std::isfinite(v.v)&&std::isfinite(v.w)&&
             std::isfinite(v.t)&&v.t>=0,"invalid Heed electron");
        int k=int(std::nearbyint(v.u/pitch));
        bool ok=true;
        if(std::abs(v.v)>=gap||std::abs(v.u)>=1.35||std::abs(v.w)>=5.){
          ++outsideGas;ok=false;
        } else if(std::hypot(v.u-k*pitch,v.v)<=radius) {
          ++insideWire;ok=false;
        }
        const auto i=e.size();e.push_back(v);
        starts<<i<<","<<v.cluster<<","<<10*v.u<<","<<10*v.v<<","<<10*v.w<<","<<v.t<<","<<k<<","<<ok<<"\n";
        if(ok)strata[k].push_back(i);
      }
      ++ncluster;
    }
    need(failed==0,"GetElectron failure; no complete source");
    U64 eligible=0;for(const auto& kv:strata)eligible+=kv.second.size();
    need(eligible>0 && strata.size()<=std::size_t(budget),"empty source or too few samples");
    // One sample per nonempty initial-u stratum, remaining allocation
    // approximately proportional to population; random within each stratum.
    // Initial stratum is NOT assigned collecting wire.
    std::map<int,int> m;
    for(const auto& kv:strata)m[kv.first]=1;
    const U64 target=std::min<U64>(eligible,budget);
    for(U64 n=strata.size();n<target;++n) {
      int best=0;double score=-1;
      for(const auto& kv:strata) {
        if(std::size_t(m[kv.first])>=kv.second.size())continue;
        const double s=double(kv.second.size())/(m[kv.first]+1);
        if(s>score){score=s;best=kv.first;}
      }
      need(score>=0,"sampling allocation failed");++m[best];
    }
    std::mt19937_64 selection(U64(seed)+0x324dd781ULL);
    Garfield::ComponentAnalyticField field;
    field.SetMedium(&gas);
    for(int k=-4;k<=4;++k)field.AddWire(k*pitch,0.,.003,2100.,"anode");
    field.AddPlaneY(-gap,0.,"cathode_minus");field.AddPlaneY(gap,0.,"cathode_plus");
    field.SetMagneticField(0.,0.,0.);
    Garfield::Sensor sensor;
    sensor.AddComponent(&field);sensor.SetArea(-1.35,-gap,-5.,1.35,gap,5.);
    std::map<int,double> weightedBirth,weightedCollected;
    U64 done=0,failures=0;
    for(auto& kv:strata) {
      const int k=kv.first;auto& pool=kv.second;
      std::shuffle(pool.begin(),pool.end(),selection);
      const double weight=double(pool.size())/m[k];
      for(int j=0;j<m[k];++j) {
        const auto i=pool[j];const auto& v=e[i];
        const unsigned avseed=1+unsigned((U64(seed)+U64(i+1)*104729ULL)%2000000000ULL);
        seedGarfield(avseed);
        Garfield::AvalancheMicroscopic avalanche(&sensor);
        avalanche.DisableAvalancheSizeLimit();
        Census census(U64(avseed)+0x9e3779b97f4a7c15ULL);
        active=&census;avalanche.SetUserHandleIonisation(ion);
        const bool ok=avalanche.AvalancheElectron(v.u,v.v,v.w,v.t,.1,0.,0.,0.);
        active=nullptr;
        int ne=0,ni=0;avalanche.GetAvalancheSize(ne,ni);
        need(ne>=0&&ni>=0,"avalanche counter overflow");
        std::map<int,U64> collected;U64 other=0,coltotal=0;
        for(std::size_t l=0;l<avalanche.GetNumberOfElectronEndpoints();++l) {
          double x0,y0,z0,t0,E0,x1,y1,z1,t1,E1;int status;
          avalanche.GetElectronEndpoint(l,x0,y0,z0,t0,E0,x1,y1,z1,t1,E1,status);
          int w=int(std::nearbyint(x1/pitch));
          if(std::hypot(x1-w*pitch,y1)<1.5*radius&&w>=-4&&w<=4){
            ++collected[w];++coltotal;
          } else ++other;
        }
        U64 total=0;for(const auto& c:census.clouds)total+=c.second.n;
        need(ni==0||total>0,"missing ion callback");
        for(const auto& c:collected) {
          endpoints<<i<<","<<c.first<<","<<c.second<<","<<weight<<"\n";
          weightedCollected[c.first]+=weight*c.second;
        }
        for(const auto& item:census.clouds) {
          const int w=item.first;const auto& c=item.second;const double n=c.n;
          const double meanT=c.st/n;
          weightedBirth[w]+=weight*n;
          moments<<i<<","<<w<<","<<c.n<<","<<weight<<","<<weight*n*efc
            <<","<<c.su/n<<","<<c.sw/n<<","<<meanT<<","<<std::sqrt(std::max(0.,c.st2/n-meanT*meanT))
            <<","<<std::exp(c.slr/n)<<","<<c.c1/n<<","<<c.s1/n<<","<<c.c2/n<<","<<c.s2/n
            <<","<<c.a/n<<","<<c.rmin<<","<<c.rmax<<"\n";
          for(const auto& b:c.sample)
            births<<i<<","<<w<<","<<10*b.u<<","<<10*b.v<<","<<10*b.w<<","<<b.t
                  <<","<<n/c.sample.size()<<","<<weight<<"\n";
        }
        seeds<<i<<","<<v.cluster<<","<<k<<","<<pool.size()<<","<<m[k]<<","<<weight
             <<","<<avseed<<","<<ok<<","<<ne<<","<<ni<<","<<total<<","<<coltotal<<","<<other<<"\n";
        ++done;if(!ok)++failures;
        seeds.flush();moments.flush();births.flush();endpoints.flush();
        std::cout<<"sample "<<done<<"/"<<target<<" primary="<<i<<" births="<<total<<" ok="<<ok<<std::endl;
      }
    }
    need(done==target,"incomplete sample");
    auto summary=make("summary.txt");
    summary<<"particle="<<particle<<"\nmomentum_GeV_c="<<momentum<<"\ntheta_deg="<<theta
           <<"\nheed_seed="<<seed<<"\nclusters="<<ncluster<<"\nreported_electrons="<<reported
           <<"\neligible_electrons="<<eligible<<"\ninside_wire_excluded="<<insideWire
           <<"\noutside_gas_excluded="<<outsideGas<<"\nget_electron_failed="<<failed
           <<"\nsampled_avalanches="<<done<<"\nfailed_avalanches="<<failures<<"\n";
    for(const auto& c:weightedBirth)summary<<"birth_wire_"<<c.first<<"_weighted_ions="<<c.second<<"\n";
    for(const auto& c:weightedCollected)summary<<"endpoint_wire_"<<c.first<<"_weighted_electrons="<<c.second<<"\n";
    summary<<"status="<<(failures?"INCOMPLETE_AVALANCHE":"COMPLETE_SAMPLED_SOURCE")<<"\n";
    summary.flush();
    need(failures==0,"microscopic avalanche failed; source incomplete");
    std::cout<<"PASS sampled source: "<<out<<std::endl;
    return 0;
  } catch(const std::exception& ex) {
    active=nullptr;std::cerr<<"HADRON ANGLE ERROR: "<<ex.what()<<std::endl;return 2;
  }
}

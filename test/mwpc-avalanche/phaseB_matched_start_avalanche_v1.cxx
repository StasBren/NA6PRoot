// Matched thermalized-electron starts: independent 9-wire microscopic avalanche pilot.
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

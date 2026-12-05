// Diagnostic electron degradation only; never called on an already transported
// Geant4 track in the production chain. No positron or avalanche simulation.
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
namespace {
std::unique_ptr<Garfield::RandomEngineRoot> engine;
void seed(unsigned s) {
  engine=std::make_unique<Garfield::RandomEngineRoot>(s);
  Garfield::Random::SetEngine(*engine);
}
}
int main(int argc,char** argv) {
  try {
    if(argc!=9)throw std::runtime_error("usage: E_eV v_mm dv N seed STATUS.csv ELECTRONS.csv IONS.csv");
    const double E=std::stod(argv[1]),v=std::stod(argv[2]),dv=std::stod(argv[3]);
    const int n=std::stoi(argv[4]);const unsigned s=std::stoul(argv[5]);
    if(!(E>=0.&&E<=100000.&&std::abs(v)<3.&&std::abs(dv)<=1.&&n>0&&n<=1000&&s>0&&s<1999999000))
      throw std::runtime_error("invalid probe parameters");
    std::ofstream st(argv[6]),el(argv[7]),io(argv[8]);
    if(!st||!el||!io)throw std::runtime_error("open output");
    st<<std::setprecision(17)<<"rep,seed,reported_electrons,reported_ions,kept_electrons,outside_gas,inside_wire\n";
    el<<std::setprecision(17)<<"rep,primary,u_mm,v_mm,w_mm,t_ns,k0,du0_mm,retained\n";
    io<<std::setprecision(17)<<"rep,ion,u_mm,v_mm,w_mm,t_ns\n";
    seed(202612037);
    Garfield::MediumMagboltz gas;gas.SetComposition("ar",70.,"co2",30.);
    gas.SetTemperature(293.15);gas.SetPressure(760.);gas.SetMaxElectronEnergy(200.);gas.Initialise(false);
    Garfield::ComponentConstant field;field.SetArea(-1.,-.3,-1.,1.,.3,1.);
    field.SetMedium(&gas);field.SetElectricField(0.,1.,0.);
    Garfield::Sensor sensor;sensor.AddComponent(&field);sensor.SetArea(-1.,-.3,-1.,1.,.3,1.);
    Garfield::TrackHeed heed;heed.SetSensor(&sensor);
    // Configure the Initialise() cross-section setup at a clean reference
    // particle momentum. The injected delta is an electron of kinetic E,
    // not a muon track; NewTrack() is never called.
    heed.SetParticle("mu-");heed.SetMomentum(1.e9);heed.EnableDeltaElectronTransport();
    for(int i=0;i<n;++i) {
      seed(s+i);
      std::cout.flush();std::cerr<<"DELTA_BEGIN "<<i<<std::endl;
      auto c=heed.TransportDeltaElectron(.075,.1*v,0.,0.,E,std::sqrt(1.-dv*dv),dv,0.);
      std::size_t kept=0,outside=0,wire=0;
      if(c.electrons.size()>2000000||c.ions.size()>2000000)throw std::runtime_error("oversize returned population");
      for(std::size_t j=0;j<c.electrons.size();++j) {
        const auto& q=c.electrons[j];
        if(!std::isfinite(q.x)||!std::isfinite(q.y)||!std::isfinite(q.z)||!std::isfinite(q.t)||q.t<0)
          throw std::runtime_error("invalid electron");
        const int k=int(std::nearbyint(q.x/.3));const double du=10.*q.x-3.*k;
        bool retain=true;
        if(std::abs(q.y)>=.3||std::abs(q.x)>1.||std::abs(q.z)>1.){++outside;retain=false;}
        else if(std::hypot(q.x-k*.3,q.y)<=.0015){++wire;retain=false;}
        else ++kept;
        el<<i<<","<<j<<","<<10.*q.x<<","<<10.*q.y<<","<<10.*q.z<<","<<q.t<<","<<k<<","<<du<<","<<retain<<"\n";
      }
      for(std::size_t j=0;j<c.ions.size();++j) {
        const auto& q=c.ions[j];
        if(!std::isfinite(q.x)||!std::isfinite(q.y)||!std::isfinite(q.z)||!std::isfinite(q.t)||q.t<0)
          throw std::runtime_error("invalid ion");
        io<<i<<","<<j<<","<<10.*q.x<<","<<10.*q.y<<","<<10.*q.z<<","<<q.t<<"\n";
      }
      st<<i<<","<<s+i<<","<<c.electrons.size()<<","<<c.ions.size()<<","<<kept<<","<<outside<<","<<wire<<"\n";
      st.flush();el.flush();io.flush();
      if(!st||!el||!io)throw std::runtime_error("output failure");
    }
    std::cout<<"DELTA_END_ALL "<<n<<std::endl;return 0;
  } catch(const std::exception& e){std::cerr<<"DELTA_ERROR "<<e.what()<<std::endl;return 2;}
}

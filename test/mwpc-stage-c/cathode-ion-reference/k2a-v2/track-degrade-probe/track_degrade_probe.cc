// P2 independent diagnostic only. No modification of Garfield++ or frozen response.
#include <chrono>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <cstdint>
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackDegrade.hh"
#include "Garfield/DegradeInterface.hh"
namespace {
std::unique_ptr<Garfield::RandomEngineRoot> engine;
void seed(unsigned s) {
  engine=std::make_unique<Garfield::RandomEngineRoot>(s);
  Garfield::Random::SetEngine(*engine);
}
class Probe: public Garfield::TrackDegrade {
 public:
  using TrackDegrade::TransportDeltaElectron;
  using TrackDegrade::IsInside;
  void setup(Garfield::Medium* gas, double E, double threshold, bool pen) {
    SetKineticEnergy(E);
    SetThresholdEnergy(threshold);
    StoreExcitations(true, .001);
    EnableBremsstrahlung(true);
    EnableFullCascade(true);
    m_penning=pen;
    if(!Initialise(gas, true)) throw std::runtime_error("Degrade initialization failed");
    SetupPenning(gas,m_rPenning,m_dPenning);
    std::cout<<std::setprecision(17)<<"DEGRADE_SETUP E_eV "<<GetKineticEnergy()
             <<" threshold_eV "<<m_ethr<<" penning "<<m_penning
             <<" gas "<<m_mediumName<<" temperature_K "<<m_temperature
             <<" pressure_Torr "<<m_pressure<<"\n";
    for(std::size_t i=0;i<m_nGas;++i)
      std::cout<<"DEGRADE_PENNING "<<i<<" "<<m_rPenning[i]<<" "<<m_dPenning[i]<<"\n";
  }
};
bool isFinite(double x){return std::isfinite(x);}
}
int main(int argc,char** argv) {
  try {
    if(argc!=10)throw std::runtime_error("usage: E_eV v_mm dv threshold_eV penning(0|1) N seed output_prefix init_E_eV");
    double E=std::stod(argv[1]),v=std::stod(argv[2]),dv=std::stod(argv[3]),thr=std::stod(argv[4]),initE=std::stod(argv[9]);
    int pen=std::stoi(argv[5]),n=std::stoi(argv[6]);unsigned s=std::stoul(argv[7]);
    if(!(E>=1000&&E<=10000&&initE>=E&&initE<=10000&&std::abs(v)<3&&std::abs(dv)<=1&&(thr==2||thr==12)&&(pen==0||pen==1)&&n>=1&&n<=512&&s>0&&s+n<1999999000))
      throw std::runtime_error("invalid parameters");
    std::string prefix=argv[8]; std::ofstream st(prefix+"_status.csv"),el(prefix+"_electrons.csv"),ex(prefix+"_excitations.csv");
    if(!st||!el||!ex)throw std::runtime_error("output open");
    st<<std::setprecision(17)<<"rep,seed,returned,low_energy,above_threshold,outside_low_energy,inside_wire_low_energy,retained,excitations,transport_cpu_ms,transport_wall_ms\n";
    el<<std::setprecision(17)<<"rep,primary,u_mm,v_mm,w_mm,t_ns,energy_eV,dx,dy,dz,low_energy,retained\n";
    ex<<std::setprecision(17)<<"rep,excitation,u_mm,v_mm,w_mm,t_ns,energy_eV\n";
    auto init0=std::chrono::steady_clock::now();auto ic0=std::clock();
    seed(202612039);
    Garfield::MediumMagboltz gas;gas.SetComposition("ar",70.,"co2",30.);
    gas.SetTemperature(293.15);gas.SetPressure(760.);gas.SetMaxElectronEnergy(200.);gas.Initialise(false);
    if(pen)gas.EnablePenningTransfer(.57,0.,"ar");
    Garfield::ComponentConstant field;field.SetArea(-1.,-.3,-1.,1.,.3,1.);field.SetMedium(&gas);field.SetElectricField(0.,1.,0.);
    Garfield::Sensor sensor;sensor.AddComponent(&field);sensor.SetArea(-1.,-.3,-1.,1.,.3,1.);
    Probe track;track.SetSensor(&sensor);track.setup(&gas,initE,thr,pen);
    if(!track.IsInside(.075,.1*v,0.)||track.IsInside(.075,.31,0.))throw std::runtime_error("sensor/medium gate");
    // getie is the same energy lookup used in the installed transport.
    // Positive rates and indices are a sanity check, not proof of grid support.
    for(double en: {thr,20.,100.,1000.,E,initE}){
      auto i=Garfield::Degrade::getie(&en);
      if(i<1||i>20000)throw std::runtime_error("energy index out of range");
      double rate=Garfield::Degrade::gettcf(&i);
      if(!isFinite(rate)||rate<=0)throw std::runtime_error("nonpositive collision rate");
      std::cout<<"DEGRADE_GRID "<<en<<" "<<i<<" "<<rate<<"\n";
    }
    std::cout<<"DEGRADE_INIT_MS "<<1000.*(std::clock()-ic0)/CLOCKS_PER_SEC<<" "
             <<std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-init0).count()<<std::endl;
    for(int rep=0;rep<n;++rep){
      seed(s+rep);std::cout<<"DEGRADE_BEGIN "<<rep<<std::endl;
      auto t0=std::chrono::steady_clock::now();auto c0=std::clock();
      auto q=track.TransportDeltaElectron(.075,.1*v,0.,0.,E,std::sqrt(1.-dv*dv),dv,0.);
      const double cpu=1000.*(std::clock()-c0)/CLOCKS_PER_SEC,wall=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
      std::size_t low=0,above=0,out=0,wire=0,kept=0;
      if(q.first.size()>2000000||q.second.size()>2000000)throw std::runtime_error("oversize");
      for(std::size_t j=0;j<q.first.size();++j){
        auto& e=q.first[j];
        if(!(isFinite(e.x)&&isFinite(e.y)&&isFinite(e.z)&&isFinite(e.t)&&isFinite(e.energy)&&isFinite(e.dx)&&isFinite(e.dy)&&isFinite(e.dz)&&e.energy>=0&&e.t>=0&&e.energy<=E+1e-6))
          throw std::runtime_error("invalid returned electron");
        bool l=e.energy<=thr+1e-9,retain=false;
        if(l){
          ++low;
          if(std::abs(e.y)>=.3||std::abs(e.x)>1.||std::abs(e.z)>1.)++out;
          else if(std::hypot(e.x-std::nearbyint(e.x/.3)*.3,e.y)<=.0015)++wire;
          else {++kept;retain=true;}
        }else ++above;
        el<<rep<<","<<j<<","<<10*e.x<<","<<10*e.y<<","<<10*e.z<<","<<e.t<<","<<e.energy<<","<<e.dx<<","<<e.dy<<","<<e.dz<<","<<l<<","<<retain<<"\n";
      }
      for(std::size_t j=0;j<q.second.size();++j){
        auto& e=q.second[j];
        if(!(isFinite(e.x)&&isFinite(e.y)&&isFinite(e.z)&&isFinite(e.t)&&isFinite(e.energy)&&e.energy>=0&&e.t>=0))
          throw std::runtime_error("invalid excitation");
        ex<<rep<<","<<j<<","<<10*e.x<<","<<10*e.y<<","<<10*e.z<<","<<e.t<<","<<e.energy<<"\n";
      }
      st<<rep<<","<<s+rep<<","<<q.first.size()<<","<<low<<","<<above<<","<<out<<","<<wire<<","<<kept<<","<<q.second.size()<<","<<cpu<<","<<wall<<"\n";
      st.flush();el.flush();ex.flush();
      if(!st||!el||!ex)throw std::runtime_error("output failure");
    }
    std::cout<<"DEGRADE_COMPLETE "<<n<<std::endl;return 0;
  }catch(const std::exception& e){std::cerr<<"DEGRADE_FAILED "<<e.what()<<std::endl;return 2;}
}

// Diagnostic only: identical gas/voltage/RKF settings to the frozen exporter,
// with variable physical wire count and sensor width. No changes to frozen code.
// Compare local trajectories; no cathode weighting or avalanche validation.
#include <Garfield/ComponentAnalyticField.hh>
#include <Garfield/DriftLineRKF.hh>
#include <Garfield/MediumMagboltz.hh>
#include <Garfield/Sensor.hh>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
namespace {
constexpr double pitch=.3, gap=.3, radius=.0015;
void need(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
struct P{double u,v,w,t;};
class Transport {
 Garfield::MediumMagboltz gas;
 Garfield::ComponentAnalyticField field;
 Garfield::Sensor sensor;
 Garfield::DriftLineRKF drift;
 double extent;
public:
 Transport(int n,const std::string& mob):drift(&sensor),extent(n*pitch/2){
  gas.SetComposition("ar",70.,"co2",30.);gas.SetTemperature(293.15);gas.SetPressure(760.);
  gas.Initialise(false);need(gas.LoadIonMobility(mob),"mobility load");
  field.SetMedium(&gas);
  for(int k=-n/2;k<=n/2;++k)field.AddWire(k*pitch,0.,.003,2100.,"anode");
  field.AddPlaneY(-gap,0.,"cathode_minus");field.AddPlaneY(gap,0.,"cathode_plus");
  field.SetMagneticField(0.,0.,0.);sensor.AddComponent(&field);
  sensor.SetArea(-extent,-gap,-5.,extent,gap,5.);
  drift.EnableSignalCalculation(false);drift.SetMaximumStepSize(.0005);
 }
 std::vector<P> run(double u,double v){
  need(std::abs(u)<extent&&std::abs(v)<gap&&v!=0&&std::hypot(u-std::round(u/pitch)*pitch,v)>radius,"invalid start");
  need(drift.DriftIon(u,v,0.,0.),"drift failed");
  P end{};int status=0;drift.GetEndPoint(end.u,end.v,end.w,end.t,status);
  need(std::isfinite(end.t)&&end.t>0&&std::abs(std::abs(end.v)-gap)<.001&&(end.v>0)==(v>0),"wrong cathode endpoint");
  auto n=drift.GetNumberOfDriftLinePoints();need(n>=1&&n<10000000,"path size");
  std::vector<P> p; p.reserve(n+2);
  for(std::size_t i=0;i<n;++i){
   P z{};drift.GetDriftLinePoint(i,z.u,z.v,z.w,z.t);
   need(std::isfinite(z.u)&&std::isfinite(z.v)&&std::isfinite(z.t)&&std::abs(z.w)<1e-8,"invalid vertex");
   if(!p.empty()){need(z.t>=p.back().t,"time order");if(z.t==p.back().t)continue;}
   p.push_back(z);
  }
  need(!p.empty()&&p.front().t>=-1e-6,"bad first vertex");
  if(p.front().t>1e-7)p.insert(p.begin(),{u,v,0.,0.});else p.front()={u,v,0.,0.};
  need(p.back().t<=end.t+1e-6,"bad last vertex");
  end.v=std::copysign(gap,end.v);
  if(p.back().t<end.t-1e-7)p.push_back(end);else p.back()=end;
  need(p.size()>=2&&p.back().t>0,"short path");return p;
 }
};
}
int main(int argc,char** argv){
 try{
  need(argc==3,"usage: wire_convergence MOBILITY NEW_DIR");
  const std::filesystem::path dir=argv[2];need(!std::filesystem::exists(dir),"refusing overwrite");
  std::filesystem::create_directories(dir);
  std::ofstream out(dir/"paths.csv");need(bool(out),"output open");
  out<<std::setprecision(17)<<"n_wires,wire,r_um,theta_index,t_ns,u_local_mm,v_mm,end_ns\n";
  int count=0;
  for(int n:{9,17,33,65}){
   Transport t(n,argv[1]);
   std::vector<int> wires={-3,0,3};if(n>=33)wires={-8,-3,0,3,8};
   for(int k:wires)for(double r:{17.,25.,100.,523.})for(int m=0;m<16;++m){
    const double th=(m+.5)*2*std::acos(-1.)/16.;
    auto p=t.run(k*pitch+r*1e-4*std::cos(th),r*1e-4*std::sin(th));
    std::size_t j=0;
    for(int ti=0;ti<=700;++ti){
     double time=ti*10.,u=p.back().u,v=p.back().v;
     if(time<p.back().t){
      while(j+1<p.size()-1&&p[j+1].t<=time)++j;
      const double f=(time-p[j].t)/(p[j+1].t-p[j].t);
      u=p[j].u+f*(p[j+1].u-p[j].u);v=p[j].v+f*(p[j+1].v-p[j].v);
     }
     out<<n<<','<<k<<','<<r<<','<<m<<','<<time<<','<<10*(u-k*pitch)<<','<<10*v<<','<<p.back().t<<'\n';
    }
    ++count;
   }
   std::cout<<"COMPLETE field "<<n<<" wires, cumulative paths "<<count<<std::endl;
  }
  out.close();need(bool(out)&&count==1024,"path census/write failure");
  std::ofstream seal(dir/"complete.txt");seal<<"paths="<<count<<"\n";
 }catch(const std::exception& e){std::cerr<<"ERROR "<<e.what()<<'\n';return 2;}return 0;
}

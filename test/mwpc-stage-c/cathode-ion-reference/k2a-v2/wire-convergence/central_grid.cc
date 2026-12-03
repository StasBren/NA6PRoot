// Separate 33-wire central-grid producer, using the tested transport class.
// Input CSV: r_um,theta_deg. Output full RKF vertices, not 10 ns samples.
#define main wire_convergence_original_main
#include "wire_convergence.cc"
#undef main
#include <sstream>
int main(int argc,char** argv){
 try{
  need(argc==4,"usage: central_grid MOBILITY STARTS.csv NEW_DIR");
  const std::filesystem::path dir=argv[3];need(!std::filesystem::exists(dir),"refusing overwrite");
  std::ifstream in(argv[2]);need(bool(in),"starts open");
  std::string l;std::getline(in,l);if(!l.empty()&&l.back()=='\r')l.pop_back();
  need(l=="r_um,theta_deg","starts header");
  std::filesystem::create_directories(dir);
  std::ofstream data(dir/"vertices.f64",std::ios::binary), grid(dir/"grid.csv");
  need(bool(data)&&bool(grid),"output open");
  grid<<std::setprecision(17)<<"row,r_um,theta_deg,first_vertex,vertices,end_ns\n";
  Transport t(33,argv[1]);long long offset=0,count=0;
  while(std::getline(in,l)){
   if(l.empty())continue;std::stringstream ss(l);std::string rstr,thstr;
   std::getline(ss,rstr,',');std::getline(ss,thstr,',');
   double r=std::stod(rstr),th=std::stod(thstr)*std::acos(-1.)/180.;
   need(std::isfinite(r)&&r>15.&&r<1000.&&std::isfinite(th),"bad start");
   auto p=t.run(r*1e-4*std::cos(th),r*1e-4*std::sin(th));
   grid<<count<<','<<r<<','<<std::stod(thstr)<<','<<offset<<','<<p.size()<<','<<p.back().t<<'\n';
   for(const auto& z:p){double v[3]={z.t,10*z.u,10*z.v};data.write(reinterpret_cast<const char*>(v),sizeof(v));}
   offset+=p.size();++count;
   if(count%200==0)std::cout<<"central paths "<<count<<std::endl;
  }
  data.close();grid.close();need(bool(data)&&bool(grid)&&count>0,"grid write failed");
  need(std::filesystem::file_size(dir/"vertices.f64")==24ULL*offset,"vertex size mismatch");
  std::ofstream seal(dir/"complete.txt");seal<<"paths="<<count<<"\nvertices="<<offset<<"\nn_wires=33\nstep_mm=0.005\n";
  seal.close();need(bool(seal),"seal write failed");
  std::cout<<"COMPLETE central grid "<<count<<" paths "<<offset<<" vertices\n";
 }catch(const std::exception& e){std::cerr<<"ERROR "<<e.what()<<'\n';return 2;}return 0;
}

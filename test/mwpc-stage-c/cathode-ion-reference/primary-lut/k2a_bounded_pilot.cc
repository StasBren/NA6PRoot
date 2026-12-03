// Bounded omission pilot, no changes to the strict evaluator or frozen kernel.
#include "K2AStripEvaluatorBounded.hh"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <filesystem>
#include <cmath>
void need(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
int main(int argc,char** argv){
 try{
  need(argc==4,"usage: KERNEL JOBS.csv FRESH_OUTPUT_DIR");
  const std::string dest=argv[3];need(!std::filesystem::exists(dest),"refusing overwrite");
  auto k=K2AStrip::KernelTable::Open(argv[1],"",true,false);
  K2AStrip::Config c;c.window_ns=100.;c.dt_ns=100.;
  K2AStrip::Evaluator strict(*k,c);
  c.omit_abs_fC=.001;c.omit_rel=1.e-6;
  K2AStrip::Evaluator bounded(*k,c);
  auto ca=c;ca.omit_abs_fC=.0001;
  auto cr=c;cr.omit_rel=1.e-9;
  K2AStrip::Evaluator tightabs(*k,ca),tightrel(*k,cr);
  std::ifstream jobs(argv[2]);need(bool(jobs),"jobs open");
  std::string l;std::getline(jobs,l);if(!l.empty()&&l.back()=='\r')l.pop_back();
  need(l=="id,moments_path,edep_eV,n_primaries,source,station","jobs header");
  std::filesystem::create_directories(dest);
  std::ofstream out(dest+"/crossings.csv"),clouds(dest+"/omitted_clouds.csv"),strips(dest+"/recovered_strip_charges.csv");
  need(bool(out)&&bool(clouds)&&bool(strips),"output open");
  out<<std::setprecision(17)<<"id,original_status,strict_usable,bounded_usable,birth_fC,original_blocked_fC,omitted_fC,omitted_fraction,omitted_clouds,tight_abs_usable,tight_rel_usable\n";
  clouds<<std::setprecision(17)<<"id,primary,wire,r_eff_um,N_fC,t_ns,m_U,m_V\n";
  strips<<std::setprecision(17)<<"id,plane,strip,Q100_ion_fC,Q100_prompt_approx_fC,omitted_physical_ion_bound_fC\n";
  int count=0,ok=0,recovered=0,blocked=0;
  while(std::getline(jobs,l)){
   if(l.empty())continue;
   std::stringstream ss(l);std::string id,p;std::getline(ss,id,',');std::getline(ss,p,',');
   auto ev=K2AStrip::ReadMomentsCsv(p);
   auto a=strict.Evaluate(ev),b=bounded.Evaluate(ev);
   need(a.status==b.status&&a.charge_fC==b.charge_fC&&a.blocked_charge_fC==b.blocked_charge_fC,"original census changed");
   need(a.shifts.size()==b.shifts.size()&&a.groups.size()==b.groups.size(),"shift/group census changed");
   for(std::size_t i=0;i<a.shifts.size();++i)
     need(a.shifts[i].primary==b.shifts[i].primary&&a.shifts[i].m_U==b.shifts[i].m_U&&a.shifts[i].m_V==b.shifts[i].m_V,"shift changed");
   bool ta=a.usable,tr=a.usable;
   if(a.usable){
    need(b.usable&&b.omitted_clouds==0&&b.omitted_fC==0,"valid event changed");
    for(int si=0;si<2;++si){const auto& x=si?a.V:a.U;const auto& y=si?b.V:b.U;
      need(x.strips==y.strips&&x.ion==y.ion&&x.electron==y.electron,"strict accepted result changed");}
    ++ok;
   }else if(b.usable){
    need((a.status&K2AStrip::kBlocking)==K2AStrip::R_EFF_ABOVE_GRID,"nonradial recovery");
    need(b.omitted_fC>0&&b.omitted_fC<=c.omit_abs_fC&&b.omitted_fC/b.charge_fC<=c.omit_rel,"bound violated");
    ta=tightabs.Evaluate(ev).usable;tr=tightrel.Evaluate(ev).usable;
    need(!ta&&!tr,"negative control failed");
    double q=0;std::size_t n=0;
    for(const auto& z:b.clouds)if(z.status&K2AStrip::R_EFF_ABOVE_GRID){
      q+=z.N_fC;++n;
      clouds<<id<<','<<z.primary<<','<<z.wire<<','<<z.r_eff_um<<','<<z.N_fC<<','<<z.t_ns<<','<<z.m_U<<','<<z.m_V<<'\n';
    }
    need(n==b.omitted_clouds&&std::abs(q-b.omitted_fC)<1e-12,"omission census mismatch");
    for(int si=0;si<2;++si){
     const auto& pl=si?b.V:b.U;std::set<int> labels;
     for(const auto& g:a.groups){int first=si?g.first_V:g.first_U;for(int i=0;i<g.n_strips;++i)labels.insert(first+i);}
     need(std::vector<int>(labels.begin(),labels.end())==pl.strips,"original channel window not preserved");
     for(std::size_t i=0;i<pl.strips.size();++i){
      need(std::isfinite(pl.ion[i])&&std::isfinite(pl.electron[i]),"nonfinite recovered charge");
      strips<<id<<','<<(si?"V":"U")<<','<<pl.strips[i]<<','<<100*pl.ion[i]<<','<<100*pl.electron[i]<<','<<b.omitted_fC<<'\n';
     }
    }
    ++recovered;std::cout<<id<<" bounded recovery "<<n<<" clouds "<<q<<" fC\n";
   }else{need(!b.omitted_clouds&&b.omitted_fC==0,"blocked event omitted cloud");++blocked;}
   out<<id<<','<<K2AStrip::StatusNames(a.status)<<','<<a.usable<<','<<b.usable<<','<<a.charge_fC<<','<<a.blocked_charge_fC<<','<<b.omitted_fC<<','<<(b.charge_fC>0?b.omitted_fC/b.charge_fC:0)<<','<<b.omitted_clouds<<','<<ta<<','<<tr<<'\n';
   ++count;
  }
  need(bool(out)&&bool(clouds)&&bool(strips),"write failed");
  need(count==4297&&ok==4286&&recovered==3&&blocked==8,"unexpected mixed sample census");
  std::cout<<"PASS_BOUNDED_OMISSION_PILOT strict_accepted="<<ok<<" recovered="<<recovered<<" still_blocked="<<blocked<<" kernel_id="<<k->kernel_id<<"\n";
 }catch(const std::exception& e){std::cerr<<"ERROR "<<e.what()<<'\n';return 2;}return 0;
}

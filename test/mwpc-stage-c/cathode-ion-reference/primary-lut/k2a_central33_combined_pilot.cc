// Compare central33 v1, extended strict, and extended bounded on identical moments.
#include "K2AStripEvaluatorCentral33Bounded.hh"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <filesystem>
#include <cmath>
void need(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
int main(int argc,char** argv){
 try{
  need(argc==5,"usage: OLD_CENTRAL_KERNEL EXTENDED_CENTRAL_KERNEL JOBS.csv FRESH_OUTPUT_DIR");
  const std::string dest=argv[4];need(!std::filesystem::exists(dest),"refusing overwrite");
  auto old=K2AStrip::KernelTable::Open(argv[1],"",true,false);
  auto k=K2AStrip::KernelTable::Open(argv[2],"",true,false);
  need(old->D.size()==137&&k->D.size()==139,"wrong D grids");
  K2AStrip::Config c;c.window_ns=150.;c.dt_ns=10.;
  K2AStrip::Evaluator previous(*old,c),strict(*k,c);
  c.omit_abs_fC=.001;c.omit_rel=1.e-6;
  K2AStrip::Evaluator bounded(*k,c);
  auto ca=c;ca.omit_abs_fC=.0001;
  auto cr=c;cr.omit_rel=1.e-9;
  K2AStrip::Evaluator tightabs(*k,ca),tightrel(*k,cr);
  std::ifstream jobs(argv[3]);need(bool(jobs),"jobs open");
  std::string l;std::getline(jobs,l);if(!l.empty()&&l.back()=='\r')l.pop_back();
  need(l=="id,moments_path,edep_eV,n_primaries,source,station","jobs header");
  std::filesystem::create_directories(dest);
  std::ofstream out(dest+"/crossings.csv"),clouds(dest+"/omitted_clouds.csv"),strips(dest+"/recovered_strip_charges.csv");
  need(bool(out)&&bool(clouds)&&bool(strips),"output open");
  out<<std::setprecision(17)<<"id,previous_status,previous_usable,original_status,strict_usable,bounded_usable,birth_fC,original_blocked_fC,omitted_fC,omitted_fraction,omitted_clouds,tight_abs_usable,tight_rel_usable\n";
  clouds<<std::setprecision(17)<<"id,primary,wire,r_eff_um,N_fC,t_ns,m_U,m_V\n";
  strips<<std::setprecision(17)<<"id,plane,strip,Q100_ion_fC,Q100_prompt_approx_fC,omitted_physical_ion_bound_fC\n";
  int count=0,ok=0,recovered=0,blocked=0,prevok=0,drecovered=0;
  double maxdelta=0.,diff2=0.,ref2=0.;
  while(std::getline(jobs,l)){
   if(l.empty())continue;
   std::stringstream ss(l);std::string id,p;std::getline(ss,id,',');std::getline(ss,p,',');
   auto ev=K2AStrip::ReadMomentsCsv(p);
   auto prev=previous.Evaluate(ev),a=strict.Evaluate(ev),b=bounded.Evaluate(ev);
   need(prev.charge_fC==a.charge_fC,"source changed");
   if(prev.usable){
    ++prevok;need(a.usable&&prev.status==a.status,"old accepted crossing changed status");
    for(int si=0;si<2;++si){
     const auto& x=si?prev.V:prev.U;const auto& y=si?a.V:a.U;
     need(x.strips==y.strips&&x.ion.size()==y.ion.size()&&x.electron.size()==y.electron.size(),"extension changed physical channels");
     for(int mode=0;mode<2;++mode){
      const auto& xx=mode?x.electron:x.ion;const auto& yy=mode?y.electron:y.ion;
      for(std::size_t j=0;j<xx.size();++j){
       double d=std::abs(xx[j]-yy[j]);
       need(std::isfinite(xx[j])&&std::isfinite(yy[j])&&d<=1e-9+1e-10*std::abs(xx[j]),"extension changed old waveform");
       maxdelta=std::max(maxdelta,d);diff2+=d*d;ref2+=xx[j]*xx[j];
      }
     }
    }
   }else if(a.usable){
    need(id=="crossing_00001459"&&(prev.status&K2AStrip::kBlocking)==K2AStrip::D_U_OUTSIDE_TABLE,"unexpected D recovery");
    ++drecovered;std::cout<<id<<" longitudinal recovery\n";
   }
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
      double qi=0.,qe=0.;
      for(int j=0;j<b.nbins;++j){
       const auto idx=i*b.nbins+j;
       need(std::isfinite(pl.ion[idx])&&std::isfinite(pl.electron[idx]),"nonfinite recovered charge");
       if(j<10){qi+=10*pl.ion[idx];qe+=10*pl.electron[idx];}
      }
      strips<<id<<','<<(si?"V":"U")<<','<<pl.strips[i]<<','<<qi<<','<<qe<<','<<b.omitted_fC<<'\n';
     }
    }
    ++recovered;std::cout<<id<<" bounded recovery "<<n<<" clouds "<<q<<" fC\n";
   }else{need(!b.omitted_clouds&&b.omitted_fC==0,"blocked event omitted cloud");++blocked;}
   out<<id<<','<<K2AStrip::StatusNames(prev.status)<<','<<prev.usable<<','<<K2AStrip::StatusNames(a.status)<<','<<a.usable<<','<<b.usable<<','<<a.charge_fC<<','<<a.blocked_charge_fC<<','<<b.omitted_fC<<','<<(b.charge_fC>0?b.omitted_fC/b.charge_fC:0)<<','<<b.omitted_clouds<<','<<ta<<','<<tr<<'\n';
   ++count;
  }
  need(bool(out)&&bool(clouds)&&bool(strips),"write failed");
  need(count==4297&&prevok==4293&&drecovered==1&&ok==4294&&recovered==3&&blocked==0,"unexpected mixed sample census");
  std::cout<<std::setprecision(17)<<"Extension waveform max absolute delta [fC/ns]="<<maxdelta<<" relative L2="<<std::sqrt(diff2/ref2)<<"\n";
  std::cout<<"PASS_CENTRAL33_COMBINED_DOMAIN_PILOT strict_accepted="<<ok<<" radial_recovered="<<recovered<<" longitudinal_recovered="<<drecovered<<" still_blocked="<<blocked<<" kernel_id="<<k->kernel_id<<"\n";
 }catch(const std::exception& e){std::cerr<<"ERROR "<<e.what()<<'\n';return 2;}return 0;
}

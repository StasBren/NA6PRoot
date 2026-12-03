// Compare original and sparse-time evaluator in separate executables (same source).
#if defined(CENTRAL33_EVAL)
#include "K2AStripEvaluatorCentral33.hh"
#elif defined(TRANSLATED_EVAL)
#include "K2AStripEvaluatorTranslated.hh"
#elif defined(SPARSE_EVAL)
#include "K2AStripEvaluatorSparse.hh"
#else
#include "../k2a-inline/K2AStripEvaluator.hh"
#endif
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
int main(int argc,char** argv){
 try{
  if(argc!=5 && argc!=6)throw std::runtime_error("usage: KERNEL JOBS.csv OUT.csv WINDOW_NS [endpoint]");
  const bool endpoint=argc==6 && std::string(argv[5])=="endpoint";
  if(argc==6&&!endpoint)throw std::runtime_error("unknown mode");
  if(std::filesystem::exists(argv[3]))throw std::runtime_error("refusing overwrite");
  auto k=K2AStrip::KernelTable::Open(argv[1],"",true,false);
  K2AStrip::Config cfg;cfg.window_ns=std::stod(argv[4]);cfg.dt_ns=endpoint?cfg.window_ns:10.;
  K2AStrip::Evaluator eval(*k,cfg);
  std::ifstream jobs(argv[2]);std::ofstream out(argv[3]);if(!jobs||!out)throw std::runtime_error("open failed");
  std::string l;std::getline(jobs,l);if(!l.empty()&&l.back()=='\r')l.pop_back();
  if(l!="id,moments_path,edep_eV,n_primaries,source,station")throw std::runtime_error("job header");
  out<<std::setprecision(17)<<"id,status,usable,birth_fC,blocked_fC,eval_ms,plane,strip,bin,ion_fC_per_ns,prompt_fC_per_ns\n";
  int count=0;
  while(std::getline(jobs,l)){
   if(l.empty())continue;std::stringstream ss(l);std::string id,p;std::getline(ss,id,',');std::getline(ss,p,',');
   auto ev=K2AStrip::ReadMomentsCsv(p);auto r=eval.Evaluate(ev);
   auto prefix=[&](){out<<id<<','<<K2AStrip::StatusNames(r.status)<<','<<r.usable<<','<<r.charge_fC<<','<<r.blocked_charge_fC<<','<<1000*r.evaluate_s<<',';};
   if(!r.usable){prefix();out<<",,,,\n";}
   else for(int si=0;si<2;++si){
    const auto& pl=si?r.V:r.U;
    for(std::size_t j=0;j<pl.strips.size();++j)for(int b=0;b<r.nbins;++b){
     prefix();out<<(si?"V":"U")<<','<<pl.strips[j]<<','<<b<<','<<pl.ion[j*r.nbins+b]<<','<<pl.electron[j*r.nbins+b]<<'\n';
    }
   }
   if(++count%250==0)std::cerr<<count<<" crossings\n";
  }
  if(!out||count==0)throw std::runtime_error("empty/failed output");
  std::cout<<"COMPLETE "<<count<<" crossings kernel "<<k->kernel_id<<" window "<<cfg.window_ns<<" ns\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}return 0;
}

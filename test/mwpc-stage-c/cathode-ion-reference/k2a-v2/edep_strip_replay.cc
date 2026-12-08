// P0c: identical central33 v2 100ns endpoint plus per-strip signed ion charge.
// Derived from primary-lut/k2a_batch_central33_100ns.cc (blob 8ed0b3c515329053e6b5ba1d3f0a81a980e11711).
// Frozen evaluator and accumulation backend unchanged. No prompt/electronics claim.
#include "../primary-lut/K2AStripEvaluatorCentral33Bounded.hh"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
struct Job {
  std::string id, file, edep, primaries, source, station;
};
std::string next(int& i,int argc,char** argv,const std::string& key) {
  if(++i>=argc) throw std::runtime_error("Missing value for "+key);
  return argv[i];
}
std::vector<Job> loadJobs(const std::string& path) {
  std::ifstream in(path);
  if(!in) throw std::runtime_error("Cannot read manifest "+path);
  std::string s;
  if(!std::getline(in,s))
    throw std::runtime_error("Empty manifest: "+path);
  // Python csv.DictWriter defaults to CRLF line endings. std::getline
  // consumes '\\n' but leaves '\r', otherwise the exact header match fails.
  if(!s.empty() && s.back()=='\r') s.pop_back();
  if(s!="id,moments_path,edep_eV,n_primaries,source,station")
    throw std::runtime_error("Manifest header mismatch: "+path+" (header="+s+")");
  std::vector<Job> jobs;
  while(std::getline(in,s)) {
    if(!s.empty() && s.back()=='\r') s.pop_back();
    if(s.empty()) continue;
    std::vector<std::string> f;
    std::size_t start=0;
    do {
      const auto end=s.find(',',start);
      f.push_back(s.substr(start,end==std::string::npos ? end : end-start));
      if(end==std::string::npos) break;
      start=end+1;
    }while(true);
    if(f.size()!=6) throw std::runtime_error("Invalid row in "+path);
    // Paths/identifiers were created by our Python preparation script, not CSV user input.
    jobs.push_back({f[0],f[1],f[2],f[3],f[4],f[5]});
  }
  if(jobs.empty())throw std::runtime_error("No jobs in "+path);
  return jobs;
}
double integrated(const K2AStrip::Plane& p,int nb,double dt,int bins) {
  if(bins>nb || (nb>0 && p.ion.size()%std::size_t(nb)))
    throw std::runtime_error("K2A ion waveform dimensions inconsistent");
  double q=0.;
  for(std::size_t i=0;i<p.ion.size();i+=std::size_t(nb))
    for(int b=0;b<bins;++b)q+=p.ion[i+b]*dt;
  return q;
}
std::string escape(const std::string& s) {
  // No commas are allowed in the generated identifier/source strings.
  if(s.find(',')!=std::string::npos || s.find('\n')!=std::string::npos)
    throw std::runtime_error("Unexpected comma/newline in manifest field");
  return s;
}
}
int main(int argc,char** argv) {
  try {
    std::string kernel,manifest,out,expected,stripout;
    for(int i=1;i<argc;++i) {
      const std::string k=argv[i];
      if(k=="--kernel") kernel=next(i,argc,argv,k);
      else if(k=="--manifest") manifest=next(i,argc,argv,k);
      else if(k=="--out") out=next(i,argc,argv,k);
      else if(k=="--strips") stripout=next(i,argc,argv,k);
      else if(k=="--kernel-id") expected=next(i,argc,argv,k);
      else throw std::runtime_error("Unknown option: "+k);
    }
    if(kernel.empty()||manifest.empty()||out.empty()||stripout.empty()||expected.empty()||out==stripout)
      throw std::runtime_error("Usage: edep_strip_replay --kernel DIR --manifest jobs.csv --out fresh_results.csv --strips fresh_strips.csv --kernel-id SHA");
    {
      std::ifstream previous(out), previousStrips(stripout);
      if(previous.good()||previousStrips.good())throw std::runtime_error("Output already exists (refusing overwrite): "+out);
    }
    const auto jobs=loadJobs(manifest);
    // Opening with verify=true recomputes the frozen kernel hash even without an expected ID.
    const auto k=K2AStrip::KernelTable::Open(kernel,expected,true,false);
    K2AStrip::Config cfg;
    cfg.model="K2A"; cfg.half_strips=5; cfg.dt_ns=100.; cfg.window_ns=100.;
    cfg.omit_abs_fC=.001;cfg.omit_rel=1e-6;
    K2AStrip::Evaluator evaluate(*k,cfg);
    std::ofstream csv(out,std::ios::out|std::ios::trunc);
    if(!csv)throw std::runtime_error("Cannot create "+out);
    std::ofstream strips(stripout,std::ios::out|std::ios::trunc);
    if(!strips)throw std::runtime_error("Cannot create "+stripout);
    strips<<std::setprecision(17)<<"id,plane,strip,Q_ion_100ns_fC\n";
    csv<<"id,source,station,edep_eV,n_primaries,n_clouds,Q_avalanche_fC,"
          "Q_U_ion_100ns_fC,Q_V_ion_100ns_fC,Q_UV_ion_100ns_fC,"
          "k2a_usable,k2a_status,blocked_charge_fC,evaluate_ms,omitted_fC,omitted_clouds\n";
    csv<<std::setprecision(17);
    std::size_t nAccept=0,nBlock=0;
    const auto begin=std::chrono::steady_clock::now();
    for(const auto& j:jobs) {
      auto event=K2AStrip::ReadMomentsCsv(j.file);
      const auto r=evaluate.Evaluate(event);
      const int bins=1;
      const double U=r.usable?integrated(r.U,r.nbins,r.dt_ns,bins):0.;
      const double V=r.usable?integrated(r.V,r.nbins,r.dt_ns,bins):0.;
      if(r.usable) {
        ++nAccept;
        if(r.nbins!=1||r.dt_ns!=100.)throw std::runtime_error("Unexpected endpoint time grid");
        const K2AStrip::Plane* planes[2]={&r.U,&r.V};
        for(int plane=0;plane<2;++plane){
          const auto& p=*planes[plane];
          if(p.ion.size()!=p.strips.size())throw std::runtime_error("Strip census");
          for(std::size_t i=0;i<p.strips.size();++i){
            const double q=p.ion[i]*r.dt_ns;
            if(!std::isfinite(q))throw std::runtime_error("Nonfinite strip charge");
            strips<<escape(j.id)<<','<<(plane==0?"U":"V")<<','<<p.strips[i]<<','<<q<<'\n';
          }
        }
      }else ++nBlock;
      csv<<escape(j.id)<<','<<escape(j.source)<<','<<escape(j.station)<<','
         <<j.edep<<','<<j.primaries<<','<<r.clouds.size()<<','
         <<r.charge_fC<<','<<U<<','<<V<<','<<U+V<<','
         <<(r.usable?"true":"false")<<','<<K2AStrip::StatusNames(r.status)<<','
         <<r.blocked_charge_fC<<','<<r.evaluate_s*1000.<<','<<r.omitted_fC<<','<<r.omitted_clouds<<'\n';
      if((nAccept+nBlock)%50==0) {
        csv.flush();
        std::cerr<<"completed "<<(nAccept+nBlock)<<"/"<<jobs.size()
                 <<" K2A_usable="<<nAccept<<" blocked="<<nBlock<<'\n';
      }
    }
    csv.flush();strips.flush();
    if(!csv||!strips)throw std::runtime_error("Failed writing endpoint or strip output");
    const double sec=std::chrono::duration<double>(
      std::chrono::steady_clock::now()-begin).count();
    std::cout<<"PASS K2A batch: "<<jobs.size()<<" crossings; accepted="<<nAccept
             <<" blocked="<<nBlock<<" kernel_id="<<k->kernel_id
             <<" process_s="<<sec<<" (100 ns endpoint; ion integral 0-100 ns; explicit bounded omission)\n";
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"K2A BATCH ERROR: "<<e.what()<<'\n';
    return 2;
  }
}

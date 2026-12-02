// Experimental batch interface to the UNCHANGED K2A evaluator.
// Load one verified kernel once; evaluate many already generated moment CSVs.
// Output ONLY total U/V ion-induced charge in first 100 ns (no waveform files).
// This is NOT a new K2A physics model and NOT the VMM response.
// Compile with primary-lut/CMakeLists.txt -> k2a_batch_100ns.
#include "K2AStripEvaluator.hh"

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
  // consumes '\\n' but leaves '\\r', otherwise the exact header match fails.
  if(!s.empty() && s.back()=='\\r') s.pop_back();
  if(s!="id,moments_path,edep_eV,n_primaries,source,station")
    throw std::runtime_error("Manifest header mismatch: "+path+" (header="+s+")");
  std::vector<Job> jobs;
  while(std::getline(in,s)) {
    if(!s.empty() && s.back()=='\\r') s.pop_back();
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
    std::string kernel,manifest,out,expected;
    for(int i=1;i<argc;++i) {
      const std::string k=argv[i];
      if(k=="--kernel") kernel=next(i,argc,argv,k);
      else if(k=="--manifest") manifest=next(i,argc,argv,k);
      else if(k=="--out") out=next(i,argc,argv,k);
      else if(k=="--kernel-id") expected=next(i,argc,argv,k);
      else throw std::runtime_error("Unknown option: "+k);
    }
    if(kernel.empty()||manifest.empty()||out.empty())
      throw std::runtime_error("Usage: k2a_batch_100ns --kernel DIR --manifest jobs.csv --out fresh_results.csv [--kernel-id SHA]");
    {
      std::ifstream previous(out);
      if(previous.good())throw std::runtime_error("Output already exists (refusing overwrite): "+out);
    }
    const auto jobs=loadJobs(manifest);
    // Opening with verify=true recomputes the frozen kernel hash even without an expected ID.
    const auto k=K2AStrip::KernelTable::Open(kernel,expected,true,false);
    K2AStrip::Config cfg;
    cfg.model="K2A"; cfg.half_strips=5; cfg.dt_ns=10.; cfg.window_ns=150.;
    K2AStrip::Evaluator evaluate(*k,cfg);
    std::ofstream csv(out,std::ios::out|std::ios::trunc);
    if(!csv)throw std::runtime_error("Cannot create "+out);
    csv<<"id,source,station,edep_eV,n_primaries,n_clouds,Q_avalanche_fC,"
          "Q_U_ion_100ns_fC,Q_V_ion_100ns_fC,Q_UV_ion_100ns_fC,"
          "k2a_usable,k2a_status,blocked_charge_fC,evaluate_ms\n";
    csv<<std::setprecision(17);
    std::size_t nAccept=0,nBlock=0;
    const auto begin=std::chrono::steady_clock::now();
    for(const auto& j:jobs) {
      auto event=K2AStrip::ReadMomentsCsv(j.file);
      const auto r=evaluate.Evaluate(event);
      const int bins=10;
      const double U=r.usable?integrated(r.U,r.nbins,r.dt_ns,bins):0.;
      const double V=r.usable?integrated(r.V,r.nbins,r.dt_ns,bins):0.;
      if(r.usable)++nAccept;else ++nBlock;
      csv<<escape(j.id)<<','<<escape(j.source)<<','<<escape(j.station)<<','
         <<j.edep<<','<<j.primaries<<','<<r.clouds.size()<<','
         <<r.charge_fC<<','<<U<<','<<V<<','<<U+V<<','
         <<(r.usable?"true":"false")<<','<<K2AStrip::StatusNames(r.status)<<','
         <<r.blocked_charge_fC<<','<<r.evaluate_s*1000.<<'\n';
      if((nAccept+nBlock)%50==0) {
        csv.flush();
        std::cerr<<"completed "<<(nAccept+nBlock)<<"/"<<jobs.size()
                 <<" K2A_usable="<<nAccept<<" blocked="<<nBlock<<'\n';
      }
    }
    if(!csv)throw std::runtime_error("Failed writing output "+out);
    const double sec=std::chrono::duration<double>(
      std::chrono::steady_clock::now()-begin).count();
    std::cout<<"PASS K2A batch: "<<jobs.size()<<" muons; accepted="<<nAccept
             <<" blocked="<<nBlock<<" kernel_id="<<k->kernel_id
             <<" process_s="<<sec<<" (150 ns evaluated; ion integral 0-100 ns)\n";
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"K2A BATCH ERROR: "<<e.what()<<'\n';
    return 2;
  }
}

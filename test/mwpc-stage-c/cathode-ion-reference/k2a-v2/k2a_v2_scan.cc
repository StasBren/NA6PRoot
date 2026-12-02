// Nonsealed 977-event K2A-v2a RESEARCH scan.
// Reads only slots explicitly named by the existing MIP summary. No archive
// enumeration, no sealed events, no ROOT/Garfield, no changing original data.
// The --experimental-radius-proposal switch is never a production approval.
#include "K2AV2.hh"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
std::string next(int& i, int n, char** v, const std::string& k) {
  if(++i>=n) throw std::runtime_error("missing value for "+k);
  return v[i];
}
std::string trimCr(std::string s) {
  if(!s.empty() && s.back()=='\r')s.pop_back();
  return s;
}
std::vector<std::string> csvSplit(const std::string& s) {
  std::vector<std::string> row;
  std::string cur; bool quoted=false;
  for(std::size_t i=0;i<s.size();++i) {
    char ch=s[i];
    if(ch=='"') {
      if(quoted && i+1<s.size() && s[i+1]=='"'){cur+='"';++i;}
      else quoted=!quoted;
    } else if(ch==',' && !quoted) {
      row.push_back(cur);cur.clear();
    } else cur+=ch;
  }
  if(quoted)throw std::runtime_error("malformed quoted CSV field");
  row.push_back(cur);
  return row;
}
struct Muon {
  std::string id, status;
  bool reference_usable=false;
  double U_100=0.,V_100=0.;
};
std::vector<Muon> readMips(const std::string& p) {
  std::ifstream in(p);
  if(!in)throw std::runtime_error("missing MIP summary "+p);
  std::string line;
  if(!std::getline(in,line))throw std::runtime_error("empty MIP summary");
  const auto fields=csvSplit(trimCr(line));
  std::map<std::string,std::size_t> cols;
  for(std::size_t i=0;i<fields.size();++i){
    if(!cols.emplace(fields[i],i).second)
      throw std::runtime_error("duplicate MIP CSV column "+fields[i]);
  }
  for(const auto& name:{"event","k2a_usable","k2a_status","U_ion_fC_t100","V_ion_fC_t100"})
    if(cols.find(name)==cols.end())
      throw std::runtime_error("MIP summary missing column "+std::string(name));
  std::vector<Muon> m;
  std::set<std::string> ids;
  while(std::getline(in,line)){
    if(line.empty())continue;
    auto r=csvSplit(trimCr(line));
    if(r.size()!=fields.size())throw std::runtime_error("MIP CSV column count mismatch");
    Muon x;
    x.id=r[cols.at("event")];
    // Prevent path traversal, unknown files and accidental sealed reads.
    if(x.id.size()<6 || x.id.compare(0,5,"muon_") ||
       !std::all_of(x.id.begin()+5,x.id.end(),[](char c){return c>='0'&&c<='9';}) ||
       !ids.insert(x.id).second)
      throw std::runtime_error("invalid/duplicate nonsealed event ID "+x.id);
    auto usable=r[cols.at("k2a_usable")];
    std::transform(usable.begin(),usable.end(),usable.begin(),
                   [](unsigned char ch){return char(std::tolower(ch));});
    if(usable!="true"&&usable!="false")
      throw std::runtime_error("bad reference K2A usable status "+usable);
    x.reference_usable=(usable=="true");
    x.status=r[cols.at("k2a_status")];
    if(x.reference_usable){
      x.U_100=std::stod(r[cols.at("U_ion_fC_t100")]);
      x.V_100=std::stod(r[cols.at("V_ion_fC_t100")]);
    }
    m.push_back(x);
  }
  if(m.size()!=977)throw std::runtime_error("expected EXACT 977 prelisted nonsealed MIP events");
  return m;
}
double Q100(const K2AStrip::Plane& p,int bins,double dt) {
  if(p.ion.size()%std::size_t(bins))
    throw std::runtime_error("invalid K2A strip-major waveform dimensions");
  double q=0;
  for(std::size_t s=0;s<p.ion.size();s+=std::size_t(bins))
    for(int i=0;i<10;++i)q+=p.ion[s+std::size_t(i)]*dt;
  return q;
}
}
int main(int argc,char** argv) {
 try{
   std::string mip,extract,kernel,out,expected;
   K2AV2::Policy policy;
   bool proposal=false;
   for(int i=1;i<argc;++i) {
     const std::string x=argv[i];
     if(x=="--mip-events")mip=next(i,argc,argv,x);
     else if(x=="--extract")extract=next(i,argc,argv,x);
     else if(x=="--kernel")kernel=next(i,argc,argv,x);
     else if(x=="--out")out=next(i,argc,argv,x);
     else if(x=="--kernel-id")expected=next(i,argc,argv,x);
     else if(x=="--max-invalid-fraction")policy.max_fraction_of_total_Q=std::stod(next(i,argc,argv,x));
     else if(x=="--max-UV-bound-fC")policy.max_UV_integrated_charge_bound_fC=std::stod(next(i,argc,argv,x));
     else if(x=="--experimental-radius-proposal")proposal=true;
     else throw std::runtime_error("unknown argument "+x);
   }
   if(mip.empty()||extract.empty()||kernel.empty()||out.empty())
     throw std::runtime_error(
       "usage: k2a_v2_scan --mip-events MIP.csv --extract NONSEALED_EVENTS_DIR "
       "--kernel KERNEL_DIR --out NEW.csv [--experimental-radius-proposal] "
       "[--max-invalid-fraction 1e-5] [--max-UV-bound-fC .01] [--kernel-id sha]");
   {std::ifstream f(out);if(f.good())
      throw std::runtime_error("output exists (refusing overwrite): "+out);}
   const auto events=readMips(mip);
   auto k=K2AStrip::KernelTable::Open(kernel,expected,true,false);
   K2AStrip::Config cfg;
   cfg.model="K2A";cfg.half_strips=5;cfg.dt_ns=10.;cfg.window_ns=150.;
   K2AStrip::Evaluator raw(*k,cfg);
   policy.allow_experimental_radius_omission=proposal;
   K2AV2::Evaluator v2(raw,policy);
   std::ofstream csv(out,std::ios::out|std::ios::trunc);
   if(!csv)throw std::runtime_error("cannot write output "+out);
   csv<<std::setprecision(17);
   csv<<"event,reference_usable,reference_status,original_150ns_status,decision,has_signal,validated_v1_signal,"
         "PROPOSAL_ONLY_NOT_VALIDATED,n_clouds,n_omitted,Q_birth_fC,Q_missing_fC,"
         "fraction_missing,conservative_UV_integrated_charge_bound_fC,"
         "changed_shifts_if_recomputed,Q_U_ion_100ns_fC,Q_V_ion_100ns_fC,Q_UV_ion_100ns_fC\n";
   std::map<std::string,int> counts;
   int exactly=0,changed=0,originalBlocked=0;
   double maxParity=0.;
   for(const auto& mu:events) {
     const auto input=K2AStrip::ReadMomentsCsv(extract+"/"+mu.id+".moments.csv");
     const auto v=v2.Evaluate(input);
     // The 150ns performance window may introduce informational
     // T_AFTER_WINDOW flags absent from the original 7000ns reference.
     // Compare BLOCKING/acceptance, not the entire status string.
     const bool originalUsable=(v.original_status & K2AStrip::kBlocking)==0;
     if(originalUsable!=mu.reference_usable)
       throw std::runtime_error(mu.id+": raw K2A blocking decision differs from MIP summary");
     if(!mu.reference_usable)++originalBlocked;
     const std::string decision=K2AV2::DecisionName(v.decision);
     ++counts[decision];
     double u=0.,vv=0.;
     if(v.has_signal) {
       u=Q100(v.signal.U,v.signal.nbins,v.signal.dt_ns);
       vv=Q100(v.signal.V,v.signal.nbins,v.signal.dt_ns);
     }
     if(v.validated_v1_signal) {
       ++exactly;
       const double du=std::abs(u-mu.U_100),dv=std::abs(vv-mu.V_100);
       maxParity=std::max(maxParity,std::max(du,dv));
       if(du>1e-5||dv>1e-5)
         throw std::runtime_error(mu.id+": v1 accepted-charge parity failed");
     }
     if(v.changed_shifts_if_recomputed)++changed;
     csv<<mu.id<<','<<(mu.reference_usable?"true":"false")<<','
        <<mu.status<<','<<v.original_status_names<<','<<decision<<','
        <<(v.has_signal?"true":"false")<<','
        <<(v.validated_v1_signal?"true":"false")<<','
        <<(v.proposal_only?"true":"false")<<','
        <<v.n_clouds_input<<','<<v.n_clouds_omitted<<','
        <<v.total_ion_birth_Q_fC<<','<<v.omitted_ion_birth_Q_fC<<','
        <<v.omitted_fraction<<','
        <<v.conservative_UV_integrated_charge_bound_fC<<','
        <<v.changed_shifts_if_recomputed<<','
        <<u<<','<<vv<<','<<u+vv<<'\n';
     if((exactly+originalBlocked)%100==0) {
       csv.flush();std::cerr<<"K2A-v2a scanned "<<(exactly+originalBlocked)
                           <<"/"<<events.size()<<" events\n";
     }
   }
   if(!csv)throw std::runtime_error("K2A-v2a CSV output failed");
   if(exactly!=929||originalBlocked!=48)
     throw std::runtime_error("original 929/48 K2A census mismatch");
   std::cout<<"PASS v1 identity in K2A-v2a: "<<exactly
            <<" usable and "<<originalBlocked<<" blocked; max dQ100 "
            <<maxParity<<" fC\n";
   for(const auto& [name,n]:counts)
     std::cout<<"DECISION "<<name<<" N="<<n<<"\n";
   std::cout<<"EVENTS_WITH_SHIFT_CHANGE="<<changed<<"\n";
   std::cout<<"Experimental proposals are NOT detector-approved responses. "
            <<"Source kernel identity "<<k->kernel_id<<"\n";
   return 0;
 }catch(const std::exception& e){
   std::cerr<<"K2A-V2A SCAN ERROR: "<<e.what()<<'\n';
   return 2;
 }
}

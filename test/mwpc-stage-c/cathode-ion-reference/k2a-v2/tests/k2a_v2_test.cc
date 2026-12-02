// K2A-v2a integration tests requiring one REAL nonsealed, previously usable
// K2A moment event. Deliberately perturbs a local copy IN MEMORY ONLY.
// Expected: untouched usable events are bitwise-identical to frozen K2A;
// tiny radius-only cloud yields a clearly labelled experimental proposal;
// missing wire and non-tiny radius must NEVER be silently accepted.
// Usage: k2a_v2_test KERNEL_DIR MOMENTS_CSV
#include "../K2AV2.hh"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
void Need(bool yes,const std::string& msg){
 if(!yes)throw std::runtime_error("FAIL "+msg);
 std::cout<<"PASS "<<msg<<"\n";
}
bool Identical(const K2AStrip::Result& a,const K2AStrip::Result& b){
 auto same=[](const std::vector<double>& x,const std::vector<double>& y){
   return x.size()==y.size() &&
          (x.empty() || std::memcmp(x.data(),y.data(),x.size()*sizeof(double))==0);
 };
 return a.status==b.status && a.U.strips==b.U.strips &&
        a.V.strips==b.V.strips &&
        same(a.U.ion,b.U.ion) && same(a.V.ion,b.V.ion) &&
        same(a.U.electron,b.U.electron) && same(a.V.electron,b.V.electron);
}
bool SameWaveforms(const K2AStrip::Result& a,const K2AStrip::Result& b){
 auto same=[](const std::vector<double>& x,const std::vector<double>& y){
   return x.size()==y.size() &&
          (x.empty() || std::memcmp(x.data(),y.data(),x.size()*sizeof(double))==0);
 };
 return a.U.strips==b.U.strips && a.V.strips==b.V.strips &&
        same(a.U.ion,b.U.ion) && same(a.V.ion,b.V.ion) &&
        same(a.U.electron,b.U.electron) && same(a.V.electron,b.V.electron);
}
}
int main(int argc,char** argv){
 try {
  if(argc!=3)throw std::runtime_error("usage: k2a_v2_test KERNEL_DIR ACCEPTED_MOMENTS_CSV");
  const auto k=K2AStrip::KernelTable::Open(argv[1],"",true,false);
  K2AStrip::Config cfg;cfg.model="K2A";cfg.half_strips=5;
  cfg.dt_ns=10.;cfg.window_ns=150.;
  K2AStrip::Evaluator v1(*k,cfg);
  auto ev=K2AStrip::ReadMomentsCsv(argv[2]);
  const auto original=v1.Evaluate(ev);
  Need(original.usable && !ev.clouds.empty(),"source real nonsealed event accepted by v1");
  K2AV2::Policy guarded;
  guarded.allow_experimental_radius_omission=false;
  K2AV2::Policy proposed=guarded;
  proposed.allow_experimental_radius_omission=true;
  K2AV2::Evaluator v2off(v1,guarded),v2on(v1,proposed);
  auto x=v2off.Evaluate(ev),y=v2on.Evaluate(ev);
  Need(x.validated_v1_signal && y.validated_v1_signal &&
       x.decision==K2AV2::Decision::EXACT_V1 &&
       y.decision==K2AV2::Decision::EXACT_V1 &&
       Identical(x.signal,original) && Identical(y.signal,original),
       "accepted v1 signal bitwise identical with experimental mode on/off");

  auto modified=ev;
  auto synthetic=ev.clouds.front();
  synthetic.primary=ev.clouds.back().primary+1;
  synthetic.wire=k->wires.front(); // supported collecting wire
  synthetic.r_eff_um=k->rn.back()+1.0;
  synthetic.N_fC=1e-6;
  modified.clouds.push_back(synthetic);
  auto r0=v1.Evaluate(modified);
  Need(!r0.usable &&
        (r0.status & K2AStrip::R_EFF_ABOVE_GRID) &&
        !(r0.status & (K2AStrip::kBlocking & ~K2AStrip::R_EFF_ABOVE_GRID)),
        "tiny injected radius cloud makes v1 block without other causes");
  auto off=v2off.Evaluate(modified);
  Need(!off.has_signal && off.decision==K2AV2::Decision::BLOCKED_POLICY_OFF,
       "v2 default fails closed for out-of-radius cloud");
  auto on=v2on.Evaluate(modified);
  Need(on.proposal_only && !on.validated_v1_signal &&
       on.decision==K2AV2::Decision::EXPERIMENTAL_RADIUS &&
       on.n_clouds_omitted==1 && on.has_signal,
       "tiny-radius proposal explicitly unvalidated and contains one omitted cloud");
  Need(std::abs(on.omitted_ion_birth_Q_fC-1e-6)<1e-13 &&
       std::abs(on.conservative_UV_integrated_charge_bound_fC-2e-6)<2e-13,
       "charge provenance and conservative integrated two-plane budget");
  Need(SameWaveforms(original,on.signal),
       "retained original waveform EXACT for synthetic zero-effect dropped cloud");

  modified.clouds.back().wire=k->wires.back()+1;
  auto badWire=v2on.Evaluate(modified);
  Need(!badWire.has_signal &&
       badWire.decision==K2AV2::Decision::BLOCKED_OTHER_DOMAIN,
       "unsupported collecting wire NEVER rescued even for tiny charge");

  modified.clouds.back().wire=k->wires.front();
  modified.clouds.back().N_fC=1.0;
  auto badLarge=v2on.Evaluate(modified);
  Need(!badLarge.has_signal &&
       badLarge.decision==K2AV2::Decision::BLOCKED_CHARGE_BUDGET,
       "nonnegligible radius-cloud charge NEVER rescued");

  // A completely invalid event must not be reinterpreted as signal.
  auto noGood=ev;
  noGood.clouds={synthetic};
  auto tooFew=v2on.Evaluate(noGood);
  Need(!tooFew.has_signal,"event with no in-grid clouds is rejected");
  std::cout<<"PASS K2A-v2a experimental invariants; no S0 physics claim\n";
  return 0;
 }catch(const std::exception& e){
  std::cerr<<"K2A-V2A UNIT TEST ERROR: "<<e.what()<<'\n';
  return 2;
 }
}

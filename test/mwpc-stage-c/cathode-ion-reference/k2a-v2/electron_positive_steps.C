// Read-only export of individual positive-deposit gas step positions.
// These are recorded step endpoints, not microscopic ionisation sites.
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
void electron_positive_steps(const char* input,const char* output) {
  TFile f(input,"READ");
  auto* t=dynamic_cast<TTree*>(f.Get("gasStepsMuonSpec"));
  if(f.IsZombie()||!t||t->GetEntries()!=114945)throw std::runtime_error("step tree census");
  TTreeReader rd(t);
  TTreeReaderValue<int> ev(rd,"event"),det(rd,"detID"),track(rd,"trackID");
  TTreeReaderValue<double> u(rd,"u_mm"),v(rd,"v_mm"),w(rd,"w_mm"),edep(rd,"edep_GeV");
  std::ofstream o(output);
  if(!o)throw std::runtime_error("output open");
  o<<std::setprecision(17)<<"step_row,event,det_id,raw_track_id,u_mm,v_mm,w_mm,edep_eV\n";
  long long nr=0;
  while(rd.Next()){
    if(*ev<0||*ev>=147||*det<0||*track<0||!std::isfinite(*u)||!std::isfinite(*v)||!std::isfinite(*w)||!std::isfinite(*edep)||*edep<=0.)
      throw std::runtime_error("invalid step row");
    o<<nr++<<","<<*ev<<","<<*det<<","<<*track<<","<<*u<<","<<*v<<","<<*w<<","<<1e9*(*edep)<<"\n";
  }
  if(nr!=t->GetEntries()||!o)throw std::runtime_error("step export incomplete");
  std::cout<<"POSITIVE_STEPS_COMPLETE "<<nr<<std::endl;
}

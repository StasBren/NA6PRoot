// Read-only census of retained primary hadrons and J/psi daughter muons.
// NA6PMC::selectParticles retains all generator primaries; kPrimary=BIT(17).
#include <TFile.h>
#include <TTree.h>
#include <TParticle.h>
#include <TSystem.h>
#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
void mixed_particle_census(const char* kine,const char* csv) {
  TFile f(kine,"READ");
  auto* t=dynamic_cast<TTree*>(f.Get("mckine"));
  std::vector<TParticle>* tr=nullptr;
  if(f.IsZombie()||!t||t->SetBranchAddress("tracks",&tr)<0){gSystem->Exit(2);return;}
  std::ofstream out(csv);
  if(!out){gSystem->Exit(2);return;}
  out<<"event,primary_hadrons,signal_muons,retained_tracks\n";
  long long nh=0,nm=0;
  for(Long64_t e=0;e<t->GetEntries();++e){
    if(t->GetEntry(e)<=0||!tr){gSystem->Exit(2);return;}
    int h=0,m=0;
    for(const auto& p:*tr){
      const int pdg=std::abs(p.GetPdgCode());
      if(p.TestBit(BIT(17))&&(pdg==211||pdg==321||pdg==2212))++h;
      if(pdg!=13)continue;
      int k=p.GetFirstMother();
      for(std::size_t depth=0;k>=0&&depth<tr->size();++depth){
        if(k>=int(tr->size())){gSystem->Exit(2);return;}
        const auto& mother=tr->at(k);
        if(mother.GetPdgCode()==443){++m;break;}
        k=mother.GetFirstMother();
      }
    }
    out<<e<<","<<h<<","<<m<<","<<tr->size()<<"\n";nh+=h;nm+=m;
  }
  std::cout<<"CENSUS events="<<t->GetEntries()<<" primary_hadrons="<<nh<<" signal_muons="<<nm<<"\n";
  if(nh==0||nm==0||!out){gSystem->Exit(2);return;}
}

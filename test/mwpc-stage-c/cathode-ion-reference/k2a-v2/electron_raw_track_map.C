// Original stack ID is preserved in TParticle::GetSecondMother() by
// NA6PMCStack::PushTrack and NA6PMC::selectTracksToSave. Not a second parent.
#include <TFile.h>
#include <TTree.h>
#include <TParticle.h>
#include <TSystem.h>
#include <TClass.h>
#include <TVirtualCollectionProxy.h>
#include <vector>
#include <set>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <iomanip>
void electron_raw_track_map(const char* kine,const char* output,const char* simlib) {
  // The installed simulation dictionary explicitly declares vector<TParticle>.
  // Load it before opening the file or binding the collection branch.
  if(gSystem->Load(simlib)<0)throw std::runtime_error("cannot load selected simLib dictionary");
  auto* c=TClass::GetClass("vector<TParticle>");
  if(!c||!c->GetCollectionProxy()||(c->GetCollectionProxy()->GetProperties() & TVirtualCollectionProxy::kIsEmulated))
    throw std::runtime_error("compiled vector<TParticle> dictionary unavailable after simLib load");
  std::cout<<"RAW_TRACK_DICTIONARY_READY "<<simlib<<std::endl;
  TFile f(kine,"READ");
  auto* t=dynamic_cast<TTree*>(f.Get("mckine"));
  if(f.IsZombie()||!t||t->GetEntries()!=147)throw std::runtime_error("MCKine census");
  std::vector<TParticle>* tracks=nullptr;
  if(t->SetBranchAddress("tracks",&tracks)<0)throw std::runtime_error("track branch");
  std::ofstream o(output);
  if(!o)throw std::runtime_error("output");
  o<<std::setprecision(17)<<"event,track_id,raw_track_id,pdg,mother_track_id,is_primary,creator_process,vx_cm,vy_cm,vz_cm,birth_time_s\n";
  long long rows=0;
  for(long long ev=0;ev<t->GetEntries();++ev) {
    if(t->GetEntry(ev)<=0||!tracks)throw std::runtime_error("read event");
    std::set<int> ids;
    for(size_t j=0;j<tracks->size();++j) {
      const auto& p=tracks->at(j);
      const int raw=p.GetSecondMother(),mother=p.GetFirstMother();
      const bool primary=p.TestBit(BIT(17));
      if(raw<0||!ids.insert(raw).second||(primary&&raw!=int(j))||mother>=int(tracks->size())||mother==int(j)) {
        std::cerr<<"RAW_ID_INVARIANT event="<<ev<<" kept="<<j<<" raw="<<raw<<" mother="<<mother<<" primary="<<primary<<" pdg="<<p.GetPdgCode()<<" ntracks="<<tracks->size()<<std::endl;
        throw std::runtime_error("original ID / mother invariant failed");
      }
      o<<ev<<","<<j<<","<<raw<<","<<p.GetPdgCode()<<","<<mother<<","<<primary<<","<<p.GetUniqueID()<<","
       <<p.Vx()<<","<<p.Vy()<<","<<p.Vz()<<","<<p.T()<< "\n";
      ++rows;
    }
  }
  if(!o)throw std::runtime_error("write failure");
  std::cout<<"RAW_TRACK_MAP_COMPLETE rows="<<rows<<std::endl;
}

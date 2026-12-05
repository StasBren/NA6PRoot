// Standalone electron-only finite gas-box transport. No VMC/NA6PRoot,
// no physical chamber walls, no avalanche, no Geant4-Heed handoff.
#include "G4RunManager.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4EmStandardPhysics.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4EmParameters.hh"
#include "G4ProductionCutsTable.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4MaterialCutsCouple.hh"
#include "G4ProductionCuts.hh"
#include "G4UserRunAction.hh"
#include "G4Run.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4UserLimits.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ParticleGun.hh"
#include "G4Electron.hh"
#include "G4Event.hh"
#include "G4UserSteppingAction.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4SystemOfUnits.hh"
#include "G4Version.hh"
#include "Randomize.hh"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
struct Job{int node,rep;long seed;double E,v,dv;};
struct Detector: G4VUserDetectorConstruction {
  double limit; G4Material* gas=nullptr;
  explicit Detector(double l):limit(l){}
  G4VPhysicalVolume* Construct() override {
    auto* nm=G4NistManager::Instance();
    auto* Ar=nm->FindOrBuildElement("Ar");auto* C=nm->FindOrBuildElement("C");auto* O=nm->FindOrBuildElement("O");
    const double ma=39.948,mc=12.011,mo=15.999,M=.7*ma+.3*(mc+2*mo);
    const double rho=101325.*M/(8.31446261815324*293.15)*1.e-6;
    gas=new G4Material("ArCO2_70_30",rho*g/cm3,3,kStateGas,293.15*kelvin,atmosphere);
    gas->AddElement(Ar,.7*ma/M);gas->AddElement(C,.3*mc/M);gas->AddElement(O,.6*mo/M);
    auto* lv=new G4LogicalVolume(new G4Box("GasBox",10*mm,3*mm,10*mm),gas,"Gas");
    if(limit>0.)lv->SetUserLimits(new G4UserLimits(limit*mm));
    std::cout<<"BOX_DENSITY_G_CM3 "<<rho<<std::endl;
    return new G4PVPlacement(nullptr,G4ThreeVector(),lv,"GasWorld",nullptr,false,0);
  }
};
struct Physics: G4VModularPhysicsList{
  explicit Physics(double cut){defaultCutValue=cut*mm;RegisterPhysics(new G4EmStandardPhysics());RegisterPhysics(new G4StepLimiterPhysics());}
  void SetCuts() override {SetCutsWithDefault();}
};
// Run initialization updates material-cuts couples and builds the tables
// before BeginOfRunAction. Inspect the actual configured gas thresholds here.
struct CutsReport: G4UserRunAction {
  const Detector& det;
  explicit CutsReport(const Detector& d):det(d){}
  void BeginOfRunAction(const G4Run*) override {
    auto* em=G4EmParameters::Instance();
    auto* pct=G4ProductionCutsTable::GetProductionCutsTable();
    std::cout<<std::setprecision(17)<<"BOX_VERSION "<<G4Version<<" LOWEST_ELECTRON_EV "<<em->LowestElectronEnergy()/eV<<std::endl;
    std::size_t found=0;
    for(size_t k=0;k<pct->GetTableSize();++k) {
      const auto* couple=pct->GetMaterialCutsCouple(k);
      if(couple->GetMaterial()!=det.gas)continue;
      const auto* cuts=couple->GetProductionCuts();
      if(!cuts)throw std::runtime_error("gas production cuts missing");
      std::cout<<"BOX_CUTS_EV gamma="<<pct->GetEnergyCutsVector(0)->at(k)/eV<<" electron="<<pct->GetEnergyCutsVector(1)->at(k)/eV<<" positron="<<pct->GetEnergyCutsVector(2)->at(k)/eV<<std::endl;
      std::cout<<"BOX_RANGE_CUTS_MM gamma="<<cuts->GetProductionCut(0)/mm<<" electron="<<cuts->GetProductionCut(1)/mm<<" positron="<<cuts->GetProductionCut(2)/mm<<std::endl;
      ++found;
    }
    if(found!=1)throw std::runtime_error("expected one initialized gas material-cuts couple");
  }
};
struct Gun: G4VUserPrimaryGeneratorAction {
  const std::vector<Job>& jobs;G4ParticleGun gun{1};
  explicit Gun(const std::vector<Job>& j):jobs(j){gun.SetParticleDefinition(G4Electron::ElectronDefinition());}
  void GeneratePrimaries(G4Event* e) override {
    const auto& j=jobs.at(e->GetEventID());
    G4Random::setTheSeed(j.seed);
    gun.SetParticlePosition(G4ThreeVector(.75*mm,j.v*mm,0.));
    gun.SetParticleMomentumDirection(G4ThreeVector(std::sqrt(1.-j.dv*j.dv),j.dv,0.));
    gun.SetParticleEnergy(j.E*eV);gun.GeneratePrimaryVertex(e);
  }
};
struct Stepper: G4UserSteppingAction {
  std::ofstream& st;std::ofstream& sec;const std::vector<Job>& jobs;
  Stepper(std::ofstream& a,std::ofstream& b,const std::vector<Job>& j):st(a),sec(b),jobs(j){}
  void UserSteppingAction(const G4Step* s) override {
    auto* tr=s->GetTrack();auto* pre=s->GetPreStepPoint();auto* post=s->GetPostStepPoint();
    int ev=G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();
    auto& j=jobs.at(ev);auto a=pre->GetPosition()/mm,b=post->GetPosition()/mm;
    auto p=pre->GetMomentum()/eV,q=post->GetMomentum()/eV;
    auto* proc=post->GetProcessDefinedStep();
    auto* children=s->GetSecondaryInCurrentStep();
    double sk=0;int ord=0;
    for(auto* c:*children){
      sk+=c->GetKineticEnergy()/eV;
      auto x=c->GetPosition()/mm;
      sec<<ev<<","<<tr->GetTrackID()<<","<<tr->GetCurrentStepNumber()<<","<<ord++<<","<<c->GetDefinition()->GetPDGEncoding()<<","<<c->GetKineticEnergy()/eV<<","<<x.x()<<","<<x.y()<<","<<x.z()<<","<<c->GetGlobalTime()/ns<<","<<(c->GetCreatorProcess()?c->GetCreatorProcess()->GetProcessName():"none")<<"\n";
    }
    st<<ev<<","<<j.node<<","<<j.rep<<","<<tr->GetTrackID()<<","<<tr->GetParentID()<<","<<tr->GetDefinition()->GetPDGEncoding()<<","<<tr->GetCurrentStepNumber()<<","
      <<a.x()<<","<<a.y()<<","<<a.z()<<","<<b.x()<<","<<b.y()<<","<<b.z()<<","<<p.x()<<","<<p.y()<<","<<p.z()<<","<<q.x()<<","<<q.y()<<","<<q.z()<<","
      <<pre->GetKineticEnergy()/eV<<","<<post->GetKineticEnergy()/eV<<","<<pre->GetGlobalTime()/ns<<","<<post->GetGlobalTime()/ns<<","<<s->GetStepLength()/mm<<","
      <<s->GetTotalEnergyDeposit()/eV<<","<<s->GetNonIonizingEnergyDeposit()/eV<<","<<(post->GetStepStatus()==fWorldBoundary)<<","<<int(tr->GetTrackStatus())<<","<<ord<<","<<sk<<","<<(proc?proc->GetProcessName():"none")<<"\n";
  }
};
int main(int argc,char** argv){
  try{
    if(argc!=7)throw std::runtime_error("usage: JOBS.txt STEP_LIMIT_mm CUT_mm MIN_CUT_eV LOWEST_eV OUTPUT_PREFIX");
    std::ifstream in(argv[1]);std::vector<Job> jobs;Job j;
    while(in>>j.node>>j.rep>>j.seed>>j.E>>j.v>>j.dv) {
      if(j.E<1000||j.E>100000||std::abs(j.v)>=3||std::abs(j.dv)>1||j.seed<=0)throw std::runtime_error("bad job");
      jobs.push_back(j);
    }
    if(!in.eof()||jobs.empty())throw std::runtime_error("bad jobs file");
    double limit=std::stod(argv[2]),cut=std::stod(argv[3]),mincut=std::stod(argv[4]),lowest=std::stod(argv[5]);
    if(limit<0||cut<=0||mincut<=0||lowest<=0)throw std::runtime_error("bad physics config");
    std::ofstream st(std::string(argv[6])+"_steps.csv"),sec(std::string(argv[6])+"_secondaries.csv");
    if(!st||!sec)throw std::runtime_error("output open");
    st<<std::setprecision(17)<<"event,node,rep,track,parent,pdg,step,u0,v0,w0,u1,v1,w1,pu0_eV,pv0_eV,pw0_eV,pu1_eV,pv1_eV,pw1_eV,T0_eV,T1_eV,t0_ns,t1_ns,length_mm,edep_eV,niel_eV,world_exit,track_status,n_secondary,secondary_KE_eV,process\n";
    sec<<std::setprecision(17)<<"event,parent_track,parent_step,ordinal,pdg,kinetic_eV,u_mm,v_mm,w_mm,t_ns,creator\n";
    auto* rm=new G4RunManager();
    rm->SetVerboseLevel(0);auto* det=new Detector(limit);rm->SetUserInitialization(det);
    rm->SetUserInitialization(new Physics(cut));
    auto* em=G4EmParameters::Instance();em->SetLowestElectronEnergy(lowest*eV);
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(mincut*eV,10*GeV);
    rm->SetUserAction(new Gun(jobs));rm->SetUserAction(new Stepper(st,sec,jobs));rm->SetUserAction(new CutsReport(*det));
    rm->Initialize();
    rm->BeamOn(jobs.size());delete rm;
    st.flush();sec.flush();if(!st||!sec)throw std::runtime_error("output failure");
    std::cout<<"G4_BOX_COMPLETE "<<jobs.size()<<std::endl;return 0;
  }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 2;}
}

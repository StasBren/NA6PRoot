// P1 v2 recovery; immutable v1 blob 656210c0a94c6ba2bd46c3aa8680fb21eb54531b.
// No Heed handoff, no avalanche, no physical walls. The gas is the world region.
#include "G4RunManager.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4EmStandardPhysics.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4EmParameters.hh"
#include "G4EmConfigurator.hh"
#include "G4LossTableManager.hh"
#include "G4PenelopeIonisationModel.hh"
#include "G4eIonisation.hh"
#include "G4eDPWACoulombScatteringModel.hh"
#include "G4EmBuilder.hh"
#include "G4EmStandUtil.hh"
#include "G4IonisParamMat.hh"
#include "G4ProcessManager.hh"
#include "G4ProcessVector.hh"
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
#include "G4UserEventAction.hh"
#include <chrono>
#include <ctime>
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
  double limit; bool iControl; G4Material* gas=nullptr;
  explicit Detector(double l,bool c):limit(l),iControl(c){}
  G4VPhysicalVolume* Construct() override {
    auto* nm=G4NistManager::Instance();
    auto* Ar=nm->FindOrBuildElement("Ar");auto* C=nm->FindOrBuildElement("C");auto* O=nm->FindOrBuildElement("O");
    const double ma=39.948,mc=12.011,mo=15.999,M=.7*ma+.3*(mc+2*mo);
    const double rho=101325.*M/(8.31446261815324*293.15)*1.e-6;
    gas=new G4Material("ArCO2_70_30",rho*g/cm3,3,kStateGas,293.15*kelvin,atmosphere);
    gas->AddElement(Ar,.7*ma/M);gas->AddElement(C,.3*mc/M);gas->AddElement(O,.6*mo/M);
    if(iControl)gas->GetIonisation()->SetMeanExcitationEnergy(189.6*eV);
    auto* lv=new G4LogicalVolume(new G4Box("GasBox",10*mm,3*mm,10*mm),gas,"Gas");
    if(limit>0.)lv->SetUserLimits(new G4UserLimits(limit*mm));
    std::cout<<"BOX_DENSITY_G_CM3 "<<rho<<std::endl;
    return new G4PVPlacement(nullptr,G4ThreeVector(),lv,"GasWorld",nullptr,false,0);
  }
};
struct FactorialEM: G4EmStandardPhysics {
  bool single,penelope;
  FactorialEM(bool s,bool p):G4EmStandardPhysics(),single(s),penelope(p){}
  void ConstructProcess() override {
    G4EmStandardPhysics::ConstructProcess();
    auto* electron=G4Electron::ElectronDefinition();
    auto* pm=electron->GetProcessManager();
    auto* list=pm->GetProcessList();
    G4VProcess *msc=nullptr,*coulomb=nullptr; G4eIonisation* ion=nullptr;
    for(int i=0;i<pm->GetProcessListLength();++i){
      auto* pr=(*list)[i];const auto& name=pr->GetProcessName();
      if(name=="msc")msc=pr;
      else if(name=="CoulombScat")coulomb=pr;
      else if(name=="eIoni")ion=dynamic_cast<G4eIonisation*>(pr);
    }
    if(!msc||!coulomb||!ion)throw std::runtime_error("unexpected standard e- process inventory");
    auto* fl=G4EmStandUtil::ModelOfFluctuations();
    if(!fl)throw std::runtime_error("null fluctuation model");
    ion->SetFluctModel(fl);
    if(penelope){auto* p=new G4PenelopeIonisationModel();p->SetHighEnergyLimit(.1*MeV);ion->AddEmModel(0,p);}
    if(single){
      pm->RemoveProcess(msc);pm->RemoveProcess(coulomb);
      G4EmBuilder::ConstructElectronSSProcess(new G4eDPWACoulombScatteringModel(false,true),electron);
    }
    std::cout<<"P1_PROCESS_INVENTORY";
    for(int i=0;i<pm->GetProcessListLength();++i)std::cout<<" "<<(*pm->GetProcessList())[i]->GetProcessName();
    std::cout<<std::endl;
  }
};
struct Physics: G4VModularPhysicsList{
  explicit Physics(double cut,const std::string& model){defaultCutValue=cut*mm;RegisterPhysics(new FactorialEM(model.rfind("SS_",0)==0,model.find("_PEN")!=std::string::npos));RegisterPhysics(new G4StepLimiterPhysics());}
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
    std::cout<<std::setprecision(17)<<"P1_GAS_I_EV "<<det.gas->GetIonisation()->GetMeanExcitationEnergy()/eV<<std::endl;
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
using Clock=std::chrono::steady_clock;
struct Totals {
  double dep=0, escape=0, niel=0, path=0, su=0,sv=0,sw=0,suu=0,svv=0,sww=0;
  long steps=0,children=0,echildren=0,bad=0,limitbad=0;
};
struct EventReport: G4UserEventAction {
  Totals& z; const std::vector<Job>& jobs; std::ofstream& out;
  Clock::time_point start; std::clock_t cpu;
  EventReport(Totals& zz,const std::vector<Job>& j,std::ofstream& o):z(zz),jobs(j),out(o){}
  void BeginOfEventAction(const G4Event*) override {z=Totals{};start=Clock::now();cpu=std::clock();}
  void EndOfEventAction(const G4Event* e) override {
    auto ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
    auto cms=1000.*(std::clock()-cpu)/CLOCKS_PER_SEC;
    const auto& j=jobs.at(e->GetEventID());
    out<<e->GetEventID()<<","<<j.node<<","<<j.rep<<","<<j.E<<","<<z.dep<<","<<z.escape<<","<<z.niel<<","<<z.path<<","<<z.steps<<","<<z.children<<","<<z.echildren<<","<<z.bad<<","<<z.limitbad<<","<<z.su<<","<<z.sv<<","<<z.sw<<","<<z.suu<<","<<z.svv<<","<<z.sww<<","<<ms<<","<<cms<<"\n";
  }
};
struct Stepper: G4UserSteppingAction {
  std::ofstream& st;std::ofstream& sec;const std::vector<Job>& jobs;
  Totals& z; bool detail; double limit;
  Stepper(std::ofstream& a,std::ofstream& b,const std::vector<Job>& j,Totals& zz,bool d,double l):st(a),sec(b),jobs(j),z(zz),detail(d),limit(l){}
  void UserSteppingAction(const G4Step* s) override {
    auto* tr=s->GetTrack();auto* pre=s->GetPreStepPoint();auto* post=s->GetPostStepPoint();
    int ev=G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();
    auto& j=jobs.at(ev);auto a=pre->GetPosition()/mm,b=post->GetPosition()/mm;
    auto p=pre->GetMomentum()/eV,q=post->GetMomentum()/eV;
    auto* proc=post->GetProcessDefinedStep();
    auto* children=s->GetSecondaryInCurrentStep();
    const double dep=s->GetTotalEnergyDeposit()/eV, niel=s->GetNonIonizingEnergyDeposit()/eV;
    const int pdg=tr->GetDefinition()->GetPDGEncoding();
    const double len=s->GetStepLength()/mm;
    z.dep+=dep;z.niel+=niel;++z.steps;
    if(tr->GetTrackID()==1)z.path+=len;
    if(post->GetStepStatus()==fWorldBoundary)z.escape+=post->GetKineticEnergy()/eV;
    if(pdg!=11&&pdg!=22)++z.bad;
    if(pdg==11&&limit>0&&len>limit+1e-6)++z.limitbad;
    auto m=(a+b)*.5;
    z.su+=dep*m.x();z.sv+=dep*m.y();z.sw+=dep*m.z();
    z.suu+=dep*m.x()*m.x();z.svv+=dep*m.y()*m.y();z.sww+=dep*m.z()*m.z();
    double sk=0;int ord=0;
    for(auto* c:*children){
      sk+=c->GetKineticEnergy()/eV;
      auto x=c->GetPosition()/mm;
      ++z.children;if(c->GetDefinition()->GetPDGEncoding()==11)++z.echildren;
      if(detail)sec<<ev<<","<<tr->GetTrackID()<<","<<tr->GetCurrentStepNumber()<<","<<ord<<","<<c->GetDefinition()->GetPDGEncoding()<<","<<c->GetKineticEnergy()/eV<<","<<x.x()<<","<<x.y()<<","<<x.z()<<","<<c->GetGlobalTime()/ns<<","<<(c->GetCreatorProcess()?c->GetCreatorProcess()->GetProcessName():"none")<<"\n";
      ++ord;
    }
    if(detail)st<<ev<<","<<j.node<<","<<j.rep<<","<<tr->GetTrackID()<<","<<tr->GetParentID()<<","<<tr->GetDefinition()->GetPDGEncoding()<<","<<tr->GetCurrentStepNumber()<<","
      <<a.x()<<","<<a.y()<<","<<a.z()<<","<<b.x()<<","<<b.y()<<","<<b.z()<<","<<p.x()<<","<<p.y()<<","<<p.z()<<","<<q.x()<<","<<q.y()<<","<<q.z()<<","
      <<pre->GetKineticEnergy()/eV<<","<<post->GetKineticEnergy()/eV<<","<<pre->GetGlobalTime()/ns<<","<<post->GetGlobalTime()/ns<<","<<s->GetStepLength()/mm<<","
      <<s->GetTotalEnergyDeposit()/eV<<","<<s->GetNonIonizingEnergyDeposit()/eV<<","<<(post->GetStepStatus()==fWorldBoundary)<<","<<int(tr->GetTrackStatus())<<","<<ord<<","<<sk<<","<<(proc?proc->GetProcessName():"none")<<"\n";
  }
};
int main(int argc,char** argv){
  try{
    if(argc!=9)throw std::runtime_error("usage: JOBS.txt STEP_LIMIT_mm CUT_mm MIN_CUT_eV LOWEST_eV OUTPUT_PREFIX URBAN_MB|URBAN_PEN|SS_MB|SS_PEN|URBAN_MB_I1896 DETAIL|SUMMARY");
    const std::string model=argv[7], mode=argv[8];
    if(model!="URBAN_MB"&&model!="URBAN_PEN"&&model!="SS_MB"&&model!="SS_PEN"&&model!="URBAN_MB_I1896")throw std::runtime_error("bad model");
    if(mode!="DETAIL"&&mode!="SUMMARY")throw std::runtime_error("bad output mode");
    const bool detail=mode=="DETAIL";
    std::ifstream in(argv[1]);std::vector<Job> jobs;Job j;
    while(in>>j.node>>j.rep>>j.seed>>j.E>>j.v>>j.dv) {
      if(j.E<1000||j.E>100000||std::abs(j.v)>=3||std::abs(j.dv)>1||j.seed<=0)throw std::runtime_error("bad job");
      jobs.push_back(j);
    }
    if(!in.eof()||jobs.empty())throw std::runtime_error("bad jobs file");
    double limit=std::stod(argv[2]),cut=std::stod(argv[3]),mincut=std::stod(argv[4]),lowest=std::stod(argv[5]);
    if(limit<0||cut<=0||mincut<=0||lowest<=0)throw std::runtime_error("bad physics config");
    std::ofstream st,sec,events(std::string(argv[6])+"_events.csv");
    if(detail){st.open(std::string(argv[6])+"_steps.csv");sec.open(std::string(argv[6])+"_secondaries.csv");}
    if(!events||(detail&&(!st||!sec)))throw std::runtime_error("output open");
    events<<std::setprecision(17)<<"event,node,rep,E_eV,edep_eV,escape_eV,niel_eV,primary_length_mm,steps,secondaries,e_secondaries,non_e_gamma,limit_violations,sum_u,sum_v,sum_w,sum_u2,sum_v2,sum_w2,wall_ms,cpu_ms\n";
    if(detail)st<<std::setprecision(17)<<"event,node,rep,track,parent,pdg,step,u0,v0,w0,u1,v1,w1,pu0_eV,pv0_eV,pw0_eV,pu1_eV,pv1_eV,pw1_eV,T0_eV,T1_eV,t0_ns,t1_ns,length_mm,edep_eV,niel_eV,world_exit,track_status,n_secondary,secondary_KE_eV,process\n";
    if(detail)sec<<std::setprecision(17)<<"event,parent_track,parent_step,ordinal,pdg,kinetic_eV,u_mm,v_mm,w_mm,t_ns,creator\n";
    auto* rm=new G4RunManager();
    rm->SetVerboseLevel(0);auto* det=new Detector(limit,model=="URBAN_MB_I1896");rm->SetUserInitialization(det);
    rm->SetUserInitialization(new Physics(cut,model));
    auto* em=G4EmParameters::Instance();em->SetLowestElectronEnergy(lowest*eV);
    em->SetVerbose(2);
    std::cout<<"BOX_REQUESTED_MODEL "<<model<<" MODE "<<mode<<std::endl;
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(mincut*eV,10*GeV);
    Totals totals;
    rm->SetUserAction(new Gun(jobs));rm->SetUserAction(new Stepper(st,sec,jobs,totals,detail,limit));rm->SetUserAction(new CutsReport(*det));
    rm->SetUserAction(new EventReport(totals,jobs,events));
    const auto t0=Clock::now();const auto c0=std::clock();
    rm->Initialize();
    const auto t1=Clock::now();const auto c1=std::clock();
    rm->BeamOn(jobs.size());
    const auto t2=Clock::now();const auto c2=std::clock();
    delete rm;
    if(detail){st.flush();sec.flush();if(!st||!sec)throw std::runtime_error("output failure");}
    events.flush();if(!events)throw std::runtime_error("event output failure");
    std::cout<<"BOX_TIMING "<<std::chrono::duration<double>(t1-t0).count()<<" "<<double(c1-c0)/CLOCKS_PER_SEC<<" "<<std::chrono::duration<double>(t2-t1).count()<<" "<<double(c2-c1)/CLOCKS_PER_SEC<<std::endl;
    std::cout<<"G4_BOX_COMPLETE "<<jobs.size()<<std::endl;return 0;
  }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 2;}
}

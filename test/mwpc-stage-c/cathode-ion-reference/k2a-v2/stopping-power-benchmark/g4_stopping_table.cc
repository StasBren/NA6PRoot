// P0d deterministic EM table diagnostic, gas construction copied from g4_pai_box.cc.
#include "G4RunManager.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4EmStandardPhysics.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4EmParameters.hh"
#include "G4EmCalculator.hh"
#include "G4IonisParamMat.hh"
#include "G4ProductionCutsTable.hh"
#include "G4MaterialCutsCouple.hh"
#include "G4ProductionCuts.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4UserLimits.hh"
#include "G4UserRunAction.hh"
#include "G4Run.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ParticleGun.hh"
#include "G4Geantino.hh"
#include "G4Electron.hh"
#include "G4Event.hh"
#include "G4Version.hh"
#include "G4SystemOfUnits.hh"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include <string>
#include <cfloat>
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

struct Physics: G4VModularPhysicsList {
  explicit Physics(bool opt4) {
    defaultCutValue=.01*mm;
    if(opt4) RegisterPhysics(new G4EmStandardPhysics_option4());
    else RegisterPhysics(new G4EmStandardPhysics());
    RegisterPhysics(new G4StepLimiterPhysics());
  }
  void SetCuts() override {SetCutsWithDefault();}
};
struct Dummy: G4VUserPrimaryGeneratorAction {
  G4ParticleGun gun{1};
  Dummy(){gun.SetParticleDefinition(G4Geantino::GeantinoDefinition());gun.SetParticleEnergy(1*keV);gun.SetParticleMomentumDirection(G4ThreeVector(1,0,0));}
  void GeneratePrimaries(G4Event* e) override {gun.GeneratePrimaryVertex(e);}
};
struct Table: G4UserRunAction {
  const Detector& det;std::ofstream& o;std::string model;
  Table(const Detector& d,std::ofstream& out,std::string m):det(d),o(out),model(m){}
  void BeginOfRunAction(const G4Run*) override {
    auto* em=G4EmParameters::Instance();
    auto* pct=G4ProductionCutsTable::GetProductionCutsTable();
    size_t found=0;double cut=-1;
    for(size_t i=0;i<pct->GetTableSize();++i){
      const auto* c=pct->GetMaterialCutsCouple(i);
      if(c->GetMaterial()!=det.gas)continue;
      ++found;cut=pct->GetEnergyCutsVector(1)->at(i)/eV;
      std::cout<<std::setprecision(17)<<"TABLE_CUTS_EV "<<pct->GetEnergyCutsVector(0)->at(i)/eV<<" "<<cut<<" "<<pct->GetEnergyCutsVector(2)->at(i)/eV<<std::endl;
      std::cout<<"TABLE_RANGE_CUTS_MM "<<c->GetProductionCuts()->GetProductionCut(0)/mm<<" "<<c->GetProductionCuts()->GetProductionCut(1)/mm<<" "<<c->GetProductionCuts()->GetProductionCut(2)/mm<<std::endl;
    }
    if(found!=1||!em->BuildCSDARange()||std::abs(cut-100)>1e-6||std::abs(em->LowestElectronEnergy()/eV-100)>1e-6)throw std::runtime_error("unexpected table/cut configuration");
    const auto* e=G4Electron::ElectronDefinition();
    const auto* m=det.gas;
    const double rho=m->GetDensity()/(g/cm3),I=m->GetIonisation()->GetMeanExcitationEnergy()/eV;
    std::cout<<"TABLE_VERSION "<<G4Version<<" MODEL "<<model<<" I_eV "<<I<<" rho_g_cm3 "<<rho<<std::endl;
    G4EmCalculator calc;
    // The unrestricted cut is larger than every possible secondary energy.
    // eIoni collisional loss and eBrem radiative loss are printed separately.
    o<<std::setprecision(17)<<"model,E_eV,I_eV,rho_g_cm3,e_cut_eV,restricted_table_eV_mm,collision_unrestricted_eV_mm,radiative_unrestricted_eV_mm,restricted_range_mm,csda_range_mm\n";
    for(double T : {100.,200.,300.,500.,750.,1000.,2000.,3000.,5000.,8000.,10000.,20000.,30000.,60000.,99999.,100000.}){
      const double E=T*eV;
      double r=calc.GetDEDX(E,e,m)/(eV/mm);
      double co=calc.ComputeDEDX(E,e,"eIoni",m,E)/(eV/mm);
      double rad=calc.ComputeDEDX(E,e,"eBrem",m,E)/(eV/mm);
      double rr=calc.GetRangeFromRestricteDEDX(E,e,m)/mm;
      double cs=calc.GetCSDARange(E,e,m)/mm;
      if(!std::isfinite(r)||!std::isfinite(co)||!std::isfinite(rad)||!std::isfinite(rr)||!std::isfinite(cs)||r<=0||co<=0||rad<0||rr<=0||cs<=0)throw std::runtime_error("invalid stopping table value at "+std::to_string(T));
      o<<model<<","<<T<<","<<I<<","<<rho<<","<<cut<<","<<r<<","<<co<<","<<rad<<","<<rr<<","<<cs<<"\n";
    }
    o.flush();if(!o)throw std::runtime_error("write table");
    std::cout<<"TABLE_COMPLETE 16"<<std::endl;
  }
};
int main(int argc,char** argv){
  try{
    if(argc!=3)throw std::runtime_error("usage: OPT0|OPT4 output.csv");
    std::string model=argv[1];if(model!="OPT0"&&model!="OPT4")throw std::runtime_error("model");
    if(std::ifstream(argv[2]).good())throw std::runtime_error("refusing overwrite");
    std::ofstream out(argv[2]);if(!out)throw std::runtime_error("output");
    auto* rm=new G4RunManager();rm->SetVerboseLevel(0);
    auto* det=new Detector(.05);rm->SetUserInitialization(det);
    rm->SetUserInitialization(new Physics(model=="OPT4"));
    auto* em=G4EmParameters::Instance();em->SetLowestElectronEnergy(100*eV);em->SetBuildCSDARange(true);em->SetVerbose(2);
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(100*eV,10*GeV);
    rm->SetUserAction(new Dummy());rm->SetUserAction(new Table(*det,out,model));
    rm->Initialize();
    // One neutral geantino solely to trigger run initialization. No electron transport.
    rm->BeamOn(1);delete rm;
    return 0;
  }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 2;}
}

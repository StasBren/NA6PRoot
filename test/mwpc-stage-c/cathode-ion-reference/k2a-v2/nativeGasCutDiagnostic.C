// Diagnostic-only wrapper around the original dimuon hook.
// Query actual converted cuts at the first SelectParticles callback, after run initialization.
// Build/load with ROOT ACLiC from a fresh run directory, not the source checkout.
#include "mwpcDimuonHooks.C"
#include "G4ProductionCutsTable.hh"
#include "G4MaterialCutsCouple.hh"
#include "G4ProductionCuts.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Region.hh"
#include "G4SystemOfUnits.hh"
#include "G4Version.hh"
#include <map>
#include <string>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <cmath>

namespace {
void dumpNativeGasCuts() {
  const std::string name = "ArCO2_MuonSpec";
  auto* table = G4ProductionCutsTable::GetProductionCutsTable();
  if (!table || !table->GetTableSize())
    throw std::runtime_error("empty production cuts table");
  const auto* ecut = table->GetEnergyCutsVector(1);
  const auto* gcut = table->GetEnergyCutsVector(0);
  const auto* pcut = table->GetEnergyCutsVector(2);
  if (!ecut || !gcut || !pcut ||
      ecut->size()!=table->GetTableSize() ||
      gcut->size()!=table->GetTableSize() ||
      pcut->size()!=table->GetTableSize())
    throw std::runtime_error("invalid converted energy-cut vectors");

  std::map<std::size_t, std::map<std::string, std::size_t>> volumes;
  std::size_t ngas = 0;
  for (auto* lv : *G4LogicalVolumeStore::GetInstance()) {
    if (!lv || !lv->GetMaterial() || lv->GetMaterial()->GetName()!=name) continue;
    auto* c = lv->GetMaterialCutsCouple();
    if (!c || c->GetMaterial()!=lv->GetMaterial() ||
        c->GetIndex()<0 || std::size_t(c->GetIndex())>=table->GetTableSize() ||
        table->GetMaterialCutsCouple(c->GetIndex())!=c || !c->IsUsed())
      throw std::runtime_error("gas logical volume has invalid/unused couple");
    if (!lv->GetRegion()) throw std::runtime_error("gas logical volume without region");
    ++volumes[c->GetIndex()][lv->GetRegion()->GetName()];
    ++ngas;
  }
  if (!ngas) throw std::runtime_error("no gas logical volumes for "+name);
  std::cout<<std::setprecision(17)<<"NATIVE_CUT_VERSION "<<G4Version<<"\n";
  for (std::size_t i=0;i<table->GetTableSize();++i) {
    auto* c=table->GetMaterialCutsCouple(i);
    if (!c || !c->GetMaterial() || c->GetMaterial()->GetName()!=name) continue;
    auto* cuts=c->GetProductionCuts();
    if (!cuts || !std::isfinite(ecut->at(i)) || ecut->at(i)<=0)
      throw std::runtime_error("invalid gas energy cut");
    std::cout<<"NATIVE_GAS_COUPLE index="<<i
             <<" used="<<c->IsUsed()
             <<" material="<<c->GetMaterial()->GetName()
             <<" density_g_cm3="<<c->GetMaterial()->GetDensity()/(g/cm3)
             <<" gamma_range_mm="<<cuts->GetProductionCut(0)/mm
             <<" electron_range_mm="<<cuts->GetProductionCut(1)/mm
             <<" positron_range_mm="<<cuts->GetProductionCut(2)/mm
             <<" gamma_cut_eV="<<gcut->at(i)/eV
             <<" electron_cut_eV="<<ecut->at(i)/eV
             <<" positron_cut_eV="<<pcut->at(i)/eV<<"\n";
    auto it=volumes.find(i);
    if (it!=volumes.end())
      for (const auto& r:it->second)
        std::cout<<"NATIVE_GAS_REGION index="<<i<<" region="<<r.first
                 <<" logical_volumes="<<r.second<<"\n";
  }
  std::cout<<"NATIVE_GAS_CUT_COMPLETE logical_volumes="<<ngas
           <<" used_gas_couples="<<volumes.size()<<std::endl;
}
} // namespace

int nativeGasCutDiagnostic(int arg, bool inout) {
  // Preserve the original AddParticles and SelectParticles behavior.
  const int rc=mwpcDimuonHooks(arg,inout);
  if (rc<0) return rc;
  if (arg==UserHook::SelectParticles && inout) {
    static bool dumped=false;
    if (!dumped) {
      try { dumpNativeGasCuts(); dumped=true; }
      catch (const std::exception& e) {
        std::cerr<<"NATIVE_GAS_CUT_FAILED "<<e.what()<<std::endl;
        return -1;
      }
    }
  }
  return rc;
}

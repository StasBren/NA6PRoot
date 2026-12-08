#!/usr/bin/env python3
"""Reproduce supplied Heed unrestricted electron stopping law at matched G4 material.
No mesh extrapolation or transport claims. Collect local source needed for next stage.
"""
import argparse,json,math,re
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha

EXPECTED={
 "heed++/code/HeedDeltaElectronCS.cpp":"8a8a76c737acea5b7f874bb09b4f8bf29e566cf44c64523cef04537849e73be3",
 "wcpplib/ioniz/e_cont_enloss.cpp":"391852a6b302fb0f360cf46c4bece828f6c0cf045bea48c9688f9e0776244296",
 "wcpplib/ioniz/e_cont_enloss.h":"6335b1e5daf58151a79375be2edca10cc22d4cb104970e378fec37e72f7edfb9"}
# CODATA constants in cm, eV, mol; density in g/cm3, ZA in mol/g.
ME=510998.95
RE=2.8179403262e-13
NA=6.02214076e23
ZBAR=19.2/1.6
ZA=19.2/(.7*39.948+.3*(12.011+2*15.999))
def stopping(E,I,rho):
    t=np.asarray(E,dtype=float)/ME
    need(np.all(t>0),"energy domain")
    g=1+t
    b2=t*(t+2)/g**2
    D=t/2
    F=-1-b2+np.log((t-D)*D)+t/(t-D)+(.5*D**2+(1+2*t)*np.log(1-D/t))/g**2
    C=1+2*math.log((I/1e9)/(28.8e-9*math.sqrt(rho*ZA)))
    need(rho<=.05,"gas density regime")
    if C<=12.25:
        x0=1.6+.1*max(0,min(4,int((C-10)/.5)+1));x1=4.
    elif C<=13.804:x0=2.;x1=5.
    else:x0=.326*C-2.5;x1=5.
    x=np.log(t*(g+1))/4.606
    # All 1–100keV points are below density-effect onset in either matched gas.
    need(np.all(x<=x0),"density effect not implemented beyond current domain")
    val=2*math.pi*RE**2*ME*NA*rho*ZA*(np.log(2*t+4)-2*math.log(I/ME)+F)/b2/10
    need(np.all(np.isfinite(val)) and np.all(val>0),"positive stopping")
    return val

def path(E,I,rho):
    if E==1000:return 0.
    # Integrate only above 1keV; no inferred thermalization or corrected table.
    # Gauss-Legendre quadrature with independent 64/128-node convergence check.
    ans=[]
    for n in (64,128):
        x,w=np.polynomial.legendre.leggauss(n)
        ans.append(float((E-1000)/2*np.dot(w,1/stopping(1000+(E-1000)*(x+1)/2,I,rho))))
    need(np.isclose(*ans,rtol=1e-10,atol=1e-10),"quadrature convergence")
    return ans[-1]

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--garfield-src",type=Path,default=Path.home()/"na6p/src/garfieldpp")
    a=ap.parse_args();R=a.root.resolve();src=R/"electron_stopping_table_v1";out=R/"heed_raw_stopping_v1"
    need(not out.exists(),"refusing overwrite")
    s=json.loads((src/"summary.json").read_text())
    need(s["status"]=="G4_TABLES_FIRST_STAGE_NOT_TRANSPORT_VALIDATION","prior status")
    for f,h in s["outputs"].items():need(sha(src/f)==h,"prior output changed "+f)
    base=a.garfield_src.resolve();hs=base/"Heed"
    for f,h in EXPECTED.items():need(sha(hs/f)==h,"local source differs from reviewed hash "+f)
    d=pd.read_csv(src/"comparison.csv",float_precision="round_trip");d=d[d.E_eV>=1000].copy()
    rho=s["material"]["rho_g_cm3"];I=s["material"]["OPT0_I_eV"];IH=15.8*ZBAR
    need(len(d)==11 and d.E_eV.is_unique and d.E_eV.min()==1000 and d.E_eV.max()==100000,"energy census")
    d["heed_raw_eV_mm"]=stopping(d.E_eV,IH,rho)
    d["heed_raw_matched_I_eV_mm"]=stopping(d.E_eV,I,rho)
    d["heed_over_OPT0"]=d.heed_raw_eV_mm/d.OPT0_collision_unrestricted_eV_mm
    d["heed_over_OPT4"]=d.heed_raw_eV_mm/d.OPT4_collision_unrestricted_eV_mm
    d["matched_I_over_OPT0"]=d.heed_raw_matched_I_eV_mm/d.OPT0_collision_unrestricted_eV_mm
    d["heed_partial_path_mm"]=[path(e,IH,rho) for e in d.E_eV]
    d["heed_matched_I_partial_path_mm"]=[path(e,I,rho) for e in d.E_eV]
    for model in ("OPT0","OPT4"):
        c=model+"_csda_range_mm";d[model+"_partial_csda_mm"]=d[c]-d[c].iloc[0]
    # This is a numerical check at matched composition, not acceptance of either model.
    need(np.max(np.abs(d.matched_I_over_OPT0-1))<1e-4,"matched-I control differs")
    out.mkdir();d.to_csv(out/"comparison.csv",index=False)
    # No guessed mesh parameters. Capture relevant source with line numbers for
    # the subsequent exact table reconstruction; record any missing files.
    candidates=["Source/TrackHeed.cc","Include/Garfield/TrackHeed.hh",
      "Heed/heed++/code/EnergyMesh.h","Heed/heed++/code/EnergyMesh.cpp",
      "Heed/heed++/code/HeedDeltaElectron.cpp","Heed/wcpplib/matter/MatterDef.h",
      "Heed/wcpplib/matter/MatterDef.cpp","Heed/wcpplib/matter/GasDef.h",
      "Heed/wcpplib/matter/GasDef.cpp","Heed/wcpplib/matter/AtomMixDef.h",
      "Heed/wcpplib/matter/AtomMixDef.cpp","Heed/wcpplib/clhep_units/WPhysicalConstants.h"]
    pattern=re.compile(r"energy.?mesh|m_emin|m_emax|m_nsteps|SetEnergyMesh|eLoss|Z_mean|A_mean|weight_quan|density|GasDef|lorbeta|classic_electr_radius|electron_mass_c2|Avogadro",re.I)
    hashes={};missing=[]
    with (out/"mesh_source_evidence.txt").open("w") as log:
        for name in candidates:
            f=base/name
            if not f.is_file():missing.append(name);continue
            hashes[name]=sha(f);lines=f.read_text(errors="replace").splitlines()
            ids=set()
            for i,l in enumerate(lines):
                if pattern.search(l):ids.update(range(max(0,i-8),min(len(lines),i+14)))
            if "EnergyMesh" in name:ids=set(range(len(lines)))
            log.write("\n=== "+name+" "+hashes[name]+" ===\n")
            log.write("\n".join(f"{i+1}: {lines[i]}" for i in sorted(ids))+"\n")
    PL.jwrite(out/"summary.json",dict(status="MATCHED_MATERIAL_RAW_HEED_FORMULA_NOT_EFFECTIVE_TABLE",
        input_sha256={str(src/"summary.json"):sha(src/"summary.json"),str(Path(__file__).resolve()):sha(Path(__file__).resolve())},
        reviewed_source_sha256=EXPECTED,evidence_source_sha256=hashes,missing_evidence=missing,
        assumptions=dict(rho_g_cm3=rho,Zbar=ZBAR,ZA_mol_g=ZA,Heed_I_eV=IH,G4_I_eV=I,constants=[ME,RE,NA]),
        max_matched_I_rel_difference=float(np.max(np.abs(d.matched_I_over_OPT0-1))),
        output_sha256={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="Raw exact algebra of supplied electron unrestricted e_cont_enloss for assumed matched material, density-effect zero verified, constants in conventional units. No actual Heed mesh, interpolation, low-energy modification or actual runtime material parameters yet. Path integral only from 1keV upward; G4 CSDA difference includes radiative contribution. No physical validation or escape prediction. Source hashes checked, not proof compiled library identity."))
    print(d[["E_eV","heed_raw_eV_mm","heed_over_OPT0","heed_over_OPT4","matched_I_over_OPT0","heed_partial_path_mm","OPT0_partial_csda_mm","OPT4_partial_csda_mm"]].to_string(index=False))
    print("MISSING EVIDENCE",missing)
    print("REPORT",out/"summary.json")
    print("SOURCE EVIDENCE",out/"mesh_source_evidence.txt")
if __name__=="__main__":main()

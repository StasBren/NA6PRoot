#!/usr/bin/env python3
"""Source-equivalent default Heed delta mesh at matched material; no new transport."""
import argparse,json,math
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from heed_raw_stopping import ME,RE,NA,ZA,ZBAR,EXPECTED
def mesh(I,rho):
    edge=[2.]
    for _ in range(200):edge.append(edge[-1]*10**(5/200))
    e=(np.asarray(edge[1:])+edge[:-1])/2
    t=e/ME;g=1+t;b2=t*(t+2)/g**2;b=np.sqrt(b2);D=t/2
    F=-1-b2+np.log((t-D)*D)+t/(t-D)+(.5*D**2+(1+2*t)*np.log(1-D/t))/g**2
    C=1+2*math.log((I/1e9)/(28.8e-9*math.sqrt(rho*ZA)))
    need(C<=12.25 and np.all(np.log(t*(g+1))/4.606<=1.6),"density-effect domain")
    y=np.maximum(0,2*np.pi*RE**2*ME*NA*rho*ZA*(np.log(2*t+4)-2*math.log(I/ME)+F)/b2/10)
    d=np.diff(y*b)/np.diff(e);i=int(np.argmin(d));need(i>1 and d[i]<0,"correction anchor")
    v=y.copy();v[:i-1]=(y[i-1]*b[i-1]+d[i]*(e[:i-1]-e[i-1]))/b[:i-1]
    need((v>0).all(),"nonpositive corrected table")
    return e,y,v,i
def interp(E,e,y):
    E=np.asarray(E,float);k=np.clip(np.searchsorted(e,E,side="right")-1,0,len(e)-2)
    return y[k]+(E-e[k])*(y[k+1]-y[k])/(e[k+1]-e[k])
def path(E,e,y):
    x=np.r_[0.,e[(e>0)&(e<E)],E];a,b=interp(x[:-1],e,y),interp(x[1:],e,y)
    need((a>0).all() and (b>0).all(),"nonpositive interpolation")
    z=(b-a)/a
    return float(np.sum(np.diff(x)/a*np.divide(np.log1p(z),z,out=np.ones_like(z),where=z!=0)))
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--garfield-src",type=Path,default=Path.home()/"na6p/src/garfieldpp")
    a=ap.parse_args();R=a.root.resolve();src=R/"heed_raw_stopping_v1";g4=R/"electron_stopping_table_v1";out=R/"heed_effective_stopping_v1"
    need(not out.exists(),"refusing overwrite")
    s=json.loads((src/"summary.json").read_text());g=json.loads((g4/"summary.json").read_text())
    need(s["status"]=="MATCHED_MATERIAL_RAW_HEED_FORMULA_NOT_EFFECTIVE_TABLE","prior status")
    for d,r,k in ((src,s,"output_sha256"),(g4,g,"outputs")):
        for f,h in r[k].items():need(sha(d/f)==h,"changed prior output "+f)
    base=a.garfield_src.resolve()
    for f,h in {**{"Heed/"+k:v for k,v in EXPECTED.items()},**s["evidence_source_sha256"]}.items():
        need(sha(base/f)==h,"source changed "+f)
    rho=g["material"]["rho_g_cm3"];IH=15.8*ZBAR;I=g["material"]["OPT0_I_eV"]
    e,y,v,i=mesh(IH,rho);ee,yy,vv,ii=mesh(I,rho)
    need(np.array_equal(e,ee),"mesh parity")
    d=pd.read_csv(g4/"comparison.csv",float_precision="round_trip")
    d["heed_effective_eV_mm"]=interp(d.E_eV,e,v);d["heed_effective_matched_I_eV_mm"]=interp(d.E_eV,e,vv)
    d["heed_integral_mm"]=[path(E,e,v) for E in d.E_eV]
    d["heed_matched_I_integral_mm"]=[path(E,e,vv) for E in d.E_eV]
    d["heed_range_over_OPT0"]=d.heed_integral_mm/d.OPT0_csda_range_mm
    d["heed_range_over_OPT4"]=d.heed_integral_mm/d.OPT4_csda_range_mm
    out.mkdir();d.to_csv(out/"comparison.csv",index=False)
    pd.DataFrame(dict(E_eV=e,raw_eV_mm=y,corrected_eV_mm=v,matched_I_raw_eV_mm=yy,matched_I_corrected_eV_mm=vv)).to_csv(out/"mesh.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="DEFAULT_MESH_MATCHED_MATERIAL_RECONSTRUCTION",inputs={str(f):sha(f) for f in (src/"summary.json",g4/"summary.json",Path(__file__).resolve())},
        correction_index=i,last_modified_eV=float(e[i-2]),anchor_eV=float(e[i-1]),matched_I_correction_index=ii,
        outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="Source-equivalent default 200-bin logarithmic mesh 2eV–200keV, arithmetic centers and exact linear interpolation/extrapolation of corrected table. Matched density/composition and conventional constants from raw calculation; not direct installed library dump. Integral of inverse interpolant down to zero, not discrete Heed transport length or projected range. No physical validation or new Monte Carlo; no ESTAR numerical comparison."))
    print("Correction",i,"last modified eV",e[i-2],"anchor eV",e[i-1])
    print(d[["E_eV","heed_effective_eV_mm","heed_integral_mm","OPT0_csda_range_mm","OPT4_csda_range_mm","heed_range_over_OPT0"]].to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()

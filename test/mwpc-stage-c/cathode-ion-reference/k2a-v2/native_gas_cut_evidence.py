#!/usr/bin/env python3
"""Read-only evidence extractor for the archived native G4 material-cuts couple table.
Never infer converted energy from a range or substitute the synthetic box cut.
"""
import argparse,hashlib,re
from pathlib import Path
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();bank=a.root/"mixed_crossings_100000_v1"
    log=bank/"transport.log"
    if not log.is_file():raise RuntimeError("archived transport.log missing: "+str(log))
    files=[log]+sorted(f for f in (bank/"transport").rglob("*") if f.is_file() and f.suffix.lower() in (".log",".out",".err"))
    units={"eV":1.,"keV":1e3,"MeV":1e6,"GeV":1e9}
    candidates=[]
    for f in files:
        data=f.read_bytes();lines=data.decode(errors="replace").splitlines()
        for i,l in enumerate(lines):
            # Material name is set by NA6PMuonSpec::addName("ArCO2").
            if not re.search(r"\bMaterial\s*:\s*.*ArCO2",l,re.I):continue
            end=min(len(lines),i+18)
            for k in range(i+1,end):
                if re.search(r"^\s*(?:Index\s*:|Material\s*:)",lines[k],re.I):
                    end=k;break
            block="\n".join(lines[max(0,i-3):end])
            e=[]
            for k in range(i,end):
                if re.search(r"Energy\s+(?:cuts|thresholds)\s*:",lines[k],re.I):
                    tail="\n".join(lines[k:min(k+4,end)])
                    e+=re.findall(r"\be-\s*(?:[:=]\s*)?([0-9.eE+-]+)\s*(eV|keV|MeV|GeV)\b",tail)
            print(f"\n=== {f}:{i+1} SHA256 {hashlib.sha256(data).hexdigest()} ===\n{block}")
            if len(e)==1:
                val=float(e[0][0])*units[e[0][1]]
                if val>0:candidates.append((str(f),i+1,val))
    if not candidates:
        raise RuntimeError("No unambiguous native ArCO2 electron energy-cut entry parsed. Inspect archived full couple table; do not infer T_c.")
    vals={x[2] for x in candidates}
    if len(vals)!=1:raise RuntimeError("Multiple native gas electron thresholds; map couples/regions separately: "+str(candidates))
    print("\nARCHIVED_PRINTED_GAS_E_MINUS_CUT_EV",next(iter(vals)))
    print("Evidence rows",candidates)
    print("Printed precision only; confirm material/couple is used by MWPC gas and all worker runs agree before choosing T_c.")
if __name__=="__main__":main()

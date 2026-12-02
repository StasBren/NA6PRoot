#!/usr/bin/env python3
"""Read-only Geant4 input -> Poisson/empirical Heed -> 2100V LUT -> K2A moments.

This deliberately DOES NOT claim microscopic 10k ground truth. Existing
1800V Heed/Garfield 10k outputs are NOT compatible with the 2100V LUT.
Run only on the already frozen, manifest-verified native 2M campaign
selection (10,000 independent generated parents for one channel).
Writes new moments CSV and compact job manifest, NEVER touches source data,
frozen K2A kernels, sealed events, ROOT or existing results.

Run using a compatible pandas/numpy environment, e.g.
  python fast10k_prepare.py --source .../jpsi/native_muon_crossings_input.csv \
      --lut .../lut_2_dir --out NEWDIR --events 100 --draw cell
See FAST10K_2100V_PLAN.md for required accuracy and K2A batch gates.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

import primary_lut as PL

FIELDS = ("source","chunk","event","hit_index","track_id","station","det_id","pdg",
          "u_in_mm","v_in_mm","w_in_mm","u_out_mm","v_out_mm","w_out_mm",
          "path_length_mm","edep_eV","momentum_GeV","heed_seed",
          "theta_u_in_deg","theta_w_in_deg")
COLS = ("id","moments_path","edep_eV","n_primaries","source","station")


def require(ok,msg):
    if not ok: raise RuntimeError(msg)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):
            h.update(block)
    return h.hexdigest()


def crossing_id(r):
    return "|".join([r["source"]]+[str(int(r[x])) for x in
                 ("chunk","event","hit_index","track_id","station","det_id")])


def load_source(path,selection_manifest):
    doc=json.loads(selection_manifest.read_text())
    require(doc.get("schema")=="NA60_PENNING057_ORIGINAL_2M_SOURCE_SELECTION_V1",
            "Not the frozen selected 2M campaign source")
    require(sha(path)==doc.get("input_sha256"),"Selected native CSV SHA256 mismatch")
    with path.open(newline="") as f:
        reader=csv.DictReader(f)
        require(set(FIELDS).issubset(reader.fieldnames or []),
                "Frozen source CSV lacks required Geant4 crossing columns")
        rows=list(reader)
    require(len(rows)==10000 and doc["n_selected"]==10000,
            "Expected exact 10,000-crossing frozen Geant4 selection")
    ids=[crossing_id(r) for r in rows]
    parents={(r["source"],int(r["chunk"]),int(r["event"])) for r in rows}
    require(len(set(ids))==len(parents)==10000,
            "Crossing or generator-parent identity collision")
    require({r["source"] for r in rows}=={doc["source"]},"Channel/source manifest mismatch")
    return rows,ids,doc


def geometry(row):
    st=int(row["station"])
    require(0<=st<=5,"Station not in 0..5")
    require(abs(int(row["pdg"]))==13,"Selected particle is not a muon")
    uin=float(row["u_in_mm"]); vin=float(row["v_in_mm"]); win=float(row["w_in_mm"])
    uout=float(row["u_out_mm"]);vout=float(row["v_out_mm"]);wout=float(row["w_out_mm"])
    p=float(row["momentum_GeV"])
    edep=float(row["edep_eV"])
    require(all(math.isfinite(x) for x in (uin,vin,win,uout,vout,wout,p,edep)),
            "Non-finite Geant4 input")
    require(p>0. and edep>=0.,"Invalid momentum/energy deposition")
    phase=1.5 if st==0 else 0.
    f=(uin-phase)/3.
    # C++ EntrancePhase uses round-away; half-way input is physically
    # ambiguous and must be checked rather than silently frame-shifted.
    nearest_integer=math.floor(f+0.5) if f>=0 else math.ceil(f-0.5)
    require(abs(abs(f-nearest_integer)-0.5)>1e-9,
            "Muon entrance at exact two-wire boundary")
    center=3.*nearest_integer+phase
    frame={"patch_shift_cm":center/10.,"u_in_mm":uin,"w_in_mm":win,
           "base_U":int(math.floor((win-0.1*uin)/1.7+0.5) if win-0.1*uin>=0
                        else math.ceil((win-0.1*uin)/1.7-0.5)),
           "base_V":int(math.floor((win+0.1*uin)/1.7+0.5) if win+0.1*uin>=0
                        else math.ceil((win+0.1*uin)/1.7-0.5)),
           "stereo_tan":0.1,"strip_pitch_mm":1.7}
    p0=np.array([uin-center,vin,0.],float)
    p1=np.array([uout-center,vout,wout-win],float)
    L=float(np.linalg.norm(p1-p0))
    require(0.05<L<100. and abs(L-float(row["path_length_mm"]))<max(.02,.005*L),
            "Geant4 chord/length mismatch")
    require(max(abs(vin),abs(vout))<=3.05, "Geant4 gas plane is beyond reference domain")
    return p0,p1,frame,p


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source",type=Path,required=True)
    ap.add_argument("--selection-manifest",type=Path)
    ap.add_argument("--lut",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--events",type=int,default=100,help="Pilot=100; full selection=10000")
    ap.add_argument("--draw",choices=("cell","knn"),default="cell")
    ap.add_argument("--k",type=int,default=None)
    ap.add_argument("--seed",type=int,default=20261202)
    a=ap.parse_args()
    require(1<=a.events<=10000,"Events must be in 1..10000")
    source=a.source.expanduser().resolve()
    m=a.selection_manifest or source.parent/"selection_manifest.json"
    m=m.expanduser().resolve()
    require(source.is_file() and m.is_file(),"Frozen source/selection manifest missing")
    require(not a.out.expanduser().exists(),
            "Output already exists; refusing overwrite: "+str(a.out))
    rows,ids,doc=load_source(source,m)
    lutpath=a.lut.expanduser().resolve()
    oracle=Path(str(lutpath)+".oracle.json")
    require(oracle.is_file(),"Missing passed LUT oracle gate: "+str(oracle))
    oj=json.loads(oracle.read_text())
    require(oj.get("pass") is True and
            Path(oj.get("lut","/nonexistent")).resolve()==lutpath,
            "LUT oracle report is not PASS for selected LUT")
    require(Path(oj.get("extract","/nonexistent")).is_dir(),
            "LUT oracle references missing source extraction")
    lut=PL.LUT(lutpath,a.draw,a.k)
    require(lut.ion is not None,"Selected LUT has no trained empirical Heed ionization model")
    # Stable randomized pilot across ALL chunks/stations. Not the first 100 rows.
    ranks=sorted(range(len(rows)),key=lambda i:
        hashlib.sha256((str(a.seed)+"|"+ids[i]).encode()).hexdigest())
    chosen=ranks[:a.events]
    # Preflight every selected crossing against the validated geometry before
    # creating any output files. A malformed rare crossing must not leave a
    # half-generated 10k production that cannot be safely rerun.
    for index in chosen:
        try:
            geometry(rows[index])
        except Exception as exc:
            raise RuntimeError("Geant4 input/geometry preflight failed for "
                               + ids[index] + ": " + str(exc)) from exc
    print("PASS complete Geant4 geometry preflight:",len(chosen),"crossings",flush=True)
    out=a.out.expanduser().resolve()
    out.mkdir(parents=True,exist_ok=False)
    (out/"moments").mkdir()
    log=(out/"events.csv").open("w",newline="")
    job=(out/"k2a_jobs.csv").open("w",newline="")
    ecols=("id","crossing_id","source","chunk","geant_event","station",
           "path_mm","momentum_GeV","beta_gamma","theta_u_deg","theta_w_deg","edep_eV",
           "clusters","n_electron_original","n_primaries_kept",
           "n_ion_clouds","Q_ion_fC","start_wires_outside_pm1",
           "min_start_wire","max_start_wire","kth_nn_um")
    ew=csv.DictWriter(log,fieldnames=ecols);ew.writeheader()
    jw=csv.DictWriter(job,fieldnames=COLS);jw.writeheader()
    started=time.perf_counter()
    for i,index in enumerate(chosen):
        r=rows[index]; cid=ids[index]
        p0,p1,frame,momentum=geometry(r)
        rng=PL.rng_for("fast10k",a.seed,cid,"fast_empirical")
        prim,st=lut.ion.generate(p0,p1,momentum/PL.ION.MU_MASS_GEV,rng,spread="empirical")
        nn_before=len(lut.kth_mm)
        mdf=PL.moments_rows(prim,frame,
                           lambda p:lut.draw(p.du0_mm,p.v0_mm,rng))
        kth_event=(max(lut.kth_mm[nn_before:])*1000.
                   if a.draw=="knn" and len(lut.kth_mm)>nn_before else "")
        tag="fast_"+str(index).zfill(5)
        f=(out/"moments"/(tag+".moments.csv")).resolve()
        PL.write_moments(mdf,f)
        primary_wires=prim.k0.to_numpy() if len(prim) else np.zeros(0,int)
        outside=int(np.count_nonzero(np.abs(primary_wires)>1))
        ew.writerow({"id":tag,"crossing_id":cid,"source":r["source"],
                     "chunk":int(r["chunk"]),
                     "geant_event":int(r["event"]),"station":int(r["station"]),
                     "path_mm":st["chord_mm"],"momentum_GeV":momentum,
                     "beta_gamma":momentum/PL.ION.MU_MASS_GEV,
                     "theta_u_deg":float(r["theta_u_in_deg"]),
                     "theta_w_deg":float(r["theta_w_in_deg"]),
                     "edep_eV":float(r["edep_eV"]),
                     "clusters":st["clusters"],"n_electron_original":st["electrons_original"],
                     "n_primaries_kept":len(prim),
                     "n_ion_clouds":len(mdf),
                     "Q_ion_fC":float(mdf.N_fC.sum()),
                     "start_wires_outside_pm1":outside,
                     "min_start_wire":int(primary_wires.min()) if len(prim) else "",
                     "max_start_wire":int(primary_wires.max()) if len(prim) else "",
                     "kth_nn_um":kth_event})
        jw.writerow(dict(zip(COLS,(tag,str(f),float(r["edep_eV"]),len(prim),
                               r["source"],int(r["station"])))) )
        if(i+1)%100==0:
            log.flush();job.flush()
            print(f"Prepared {i+1}/{len(chosen)} Geant4 muons",flush=True)
    job.close();log.close()
    meta={"status":"exploratory fast prediction — NOT microscopic truth / NOT validated",
          "source_selection":str(source),"source_sha256":sha(source),
          "selection_manifest":str(m),"selection_manifest_sha256":sha(m),
          "source_generated_parents":2000000,"source_channel":doc["channel"],
          "n_source_selected":10000,"events_generated":len(chosen),
          "sampling":"SHA-rank across 10000 distinct generator parents",
          "lut":str(lutpath),
          "lut_oracle_report":str(oracle),
          "lut_oracle_sha256":sha(oracle),
          "lut_json_sha256":sha(Path(a.lut).expanduser()/"lut.json"),
          "lut_npz_sha256":sha(Path(a.lut).expanduser()/"lut.npz"),
          "ionization_npz_sha256":sha(Path(a.lut).expanduser()/"ionization.npz"),
          "draw":{"mode":a.draw,"k":a.k},"seed":a.seed,
          "geometry":"3 mm anodes; station 0 phase 1.5 mm, others phase 0; 2100 V model, B=0",
          "n_generated_without_geant4_reexecution":len(chosen),
          "elapsed_prepare_seconds":time.perf_counter()-started,
          "next_stage":"k2a_batch_100ns (after strict 100ns batch parity gate!)"}
    (out/"manifest.json").write_text(json.dumps(meta,indent=2,sort_keys=True)+"\n")
    print("PASS fast10k moment preparation:",len(chosen),"events")
    print("K2A batch input:",out/"k2a_jobs.csv")
    print("OUTPUT:",out)


if __name__=="__main__":
    try:main()
    except Exception as e:
        print("FAST10K PREPARE ERROR:",e,file=sys.stderr)
        sys.exit(2)

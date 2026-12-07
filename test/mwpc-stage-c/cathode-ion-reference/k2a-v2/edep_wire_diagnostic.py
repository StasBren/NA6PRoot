#!/usr/bin/env python3
"""Exact wire occupancy in frozen LUT2; read-only source/response diagnosis."""
import argparse,json,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from edep_source_screen import placements,keep,measures,within
from edep_lut2_birth_screen import cells,aggregates,candidate,reference,pool_arrays,mixed
from edep_k2a_low_energy import ARMS,boot
from full_crossing_lut2_validation import lut_paths

SALT="edep-wire-diagnostic-20261207"
B=4000
def pools(lut):
    z=lut.z;dk=z["cl_dk"].astype(int);nrec=len(z["rec_n"])
    need(np.all(z["cl_dk"]==dk) and (z["cl_N_fC"]>0).all(),"invalid LUT marks")
    sets=[set(dk[int(f):int(f)+int(n)]) for f,n in zip(z["rec_first"],z["rec_n"])]
    need(len(sets)==nrec,"LUT record count")
    L=4+int(np.max(np.abs(dk),initial=0));axis=np.arange(-L,L+1)
    p0=[];single=[];touch=[]
    for c in range(len(z["pool_start"])-1):
        ids=z["pool_idx"][z["pool_start"][c]:z["pool_start"][c+1]].astype(int)
        need(len(ids)>0,"empty pool")
        ss=[sets[i] for i in ids];p0.append(sum(not x for x in ss)/len(ss))
        s=np.zeros(len(axis));t=s.copy()
        for x in ss:
            for k in x:t[k+L]+=1
            if len(x)==1:s[next(iter(x))+L]+=1
        single.append(s/len(ss));touch.append(t/len(ss))
    return axis,np.array(p0),np.array(single),np.array(touch)

def occupancy(p0,one,touch,weight=None):
    # one[i,w] = P(mark occupies exactly wire w), touch[i,w] = P(mark touches w).
    # For candidate, N~Binomial(k,mu/k) iid location/avalanche marks; reference fixed independent marks.
    W=one.shape[1]
    need(np.all(p0>=0) and np.all(p0<=1) and np.all(one>=0) and np.all(touch>=0)
         and np.all(touch<=1) and np.all(one<=touch+1e-12)
         and np.all(p0+one.sum(axis=1)<=1+1e-12),"invalid wire probabilities")
    if weight is None:
        zero=float(np.prod(p0));only=np.prod(np.clip(p0[:,None]+one,0,1),axis=0)-zero
        count=float(np.sum(1-np.prod(np.clip(1-touch,0,1),axis=0)))
    else:
        mu=float(weight.sum())
        if mu==0:return np.array([1.,0.,0.])
        k=max(1,int(np.ceil(mu/.8)));prob=mu/k
        g=lambda a:np.clip(1-prob+prob*a,0,1)**k
        zp=float(np.dot(weight,p0)/mu);sp=weight@one/mu;tp=weight@touch/mu
        zero=float(g(zp));only=g(zp+sp)-zero
        count=float(np.sum(1-g(1-tp)))
    multi=1-zero-float(only.sum())
    need(-1e-9<=multi<=1+1e-9 and count>=-1e-9 and count<=W+1e-9,"invalid occupancy")
    return np.array([zero,max(0.,min(1.,multi)),max(0.,count)])

def marks(lut,table,z,nearest=False):
    ax,p0,one,touch=table;L=int(ax[-1]);W=len(ax)
    k=np.rint(z[:,0]/3.).astype(int)
    need((np.abs(k)<=4).all(),"source wire outside gas box")
    if nearest:
        t=np.zeros((len(z),W));t[np.arange(len(z)),k+L]=1.
        return np.zeros(len(z)),t,t
    c=cells(lut,z);u=z[:,0]-3*k
    su,_=PL.fold_signs(u,z[:,1],lut.grid.fold)
    # Lookup relative offsets in the folded frame, undo reflection and add start wire.
    ix=(ax[None,:]-k[:,None])*su[:,None]+L
    good=(ix>=0)&(ix<W);ix=np.clip(ix,0,W-1)
    a=one[c[:,None],ix]*good;b=touch[c[:,None],ix]*good
    need(np.allclose(a.sum(axis=1),one[c].sum(axis=1),atol=1e-12)
         and np.allclose(b.sum(axis=1),touch[c].sum(axis=1),atol=1e-12),"truncated wire axis")
    return p0[c],a,b

def evaluate(lut,table,r,z,w,n,is_candidate):
    vals=np.zeros((n,6))
    m=marks(lut,table,z);near=marks(lut,table,z,True)
    order=np.argsort(r,kind="stable");counts=np.bincount(r,minlength=n)
    edges=np.r_[0,np.cumsum(counts)]
    for i in range(n):
        ix=order[edges[i]:edges[i+1]];q=w[ix] if is_candidate else None
        vals[i,:3]=occupancy(*(v[ix] for v in m),q)
        vals[i,3:]=occupancy(*(v[ix] for v in near),q)
    return vals

def broaden(r,z,w,n,sigma):
    # Development-only u-spread sensitivity. Three-point normal quadrature; preserve
    # post-cut expected total per event; reject outside gas/wire rather than clamp.
    zz=np.repeat(z,3,axis=0);rr=np.repeat(r,3)
    zz[:,0]+=np.tile(np.array([-np.sqrt(3)*sigma,0.,np.sqrt(3)*sigma]),len(z))
    ww=np.repeat(w,3)*np.tile([1/6,2/3,1/6],len(w));valid=keep(zz)
    before=np.bincount(r,weights=w,minlength=n);after=np.bincount(rr[valid],weights=ww[valid],minlength=n)
    need(np.all(after[before>0]>0),"central quadrature point lost")
    scale=np.divide(before,after,out=np.zeros_like(before),where=after>0)
    q=ww[valid]*scale[rr[valid]]
    need(np.allclose(np.bincount(rr[valid],weights=q,minlength=n),before,rtol=1e-12,atol=1e-9),"mass preservation")
    return rr[valid],zz[valid],q,float((before.sum()-after.sum())/max(before.sum(),1e-300))

def diff_ci(x,y,rng):
    return np.quantile(x[rng.integers(len(x),size=(B,len(x)))].mean(axis=1)-
        y[rng.integers(len(y),size=(B,len(y)))].mean(axis=1),[.025,.975]).tolist()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();src=R/"edep_offgrid_domain_v1";out=R/"edep_wire_diagnostic_v1"
    need(not out.exists(),"refusing overwrite");t0=time.perf_counter()
    s=json.loads((src/"summary.json").read_text());p=json.loads((src/"plan.json").read_text())
    need(s["status"]=="FRESH_OFFGRID_RESPONSE_DIAGNOSTIC" and s["n"]==p["n"]==256 and s["rows"]==7680,"source census")
    need(sha(src/"plan.json")==s["plan_sha256"],"plan changed")
    for f,h in {**s["hashes"],**s["raw_sha256"]}.items():need(sha(src/f)==h,"changed input "+f)
    ld,kd=lut_paths(R);lut=PL.LUT(ld,"cell")
    for f in (ld/"lut.json",ld/"lut.npz",kd/"kernel.json"):need(sha(f)==p["inputs"][str(f)],"frozen model changed")
    # Small independent algebra controls: two deterministic single-wire marks.
    q=np.array([[1.,0.],[0.,1.]])
    need(np.allclose(occupancy(np.zeros(2),q,q),[0,1,2]),"fixed mark control")
    # Two equally likely wires, mean N=1.6 -> two binomial trials p=.8.
    need(np.allclose(occupancy(np.zeros(2),q,q,np.array([.8,.8])),[.04,.32,1.28]),"binomial mark control")
    table=pools(lut);arr=pool_arrays(lut);n=s["n"]
    ledger=pd.read_csv(src/"ledger.csv",float_precision="round_trip")
    need(ledger.id.is_unique and len(ledger)==7680 and ledger.usable.all(),"ledger identity/coverage")
    batch=pd.read_csv(src/"batch.csv",float_precision="round_trip")
    need(batch.id.is_unique and set(batch.id)==set(ledger.loc[ledger.n_clouds>0,"id"]),"batch identity")
    omitted=batch[(batch.omitted_fC>0)|(batch.k2a_status.str.contains("R_EFF_ABOVE_GRID",na=False))].copy()
    need((batch.omitted_fC>=0).all(),"negative omission")
    if len(omitted):
        need(omitted.k2a_usable.all() and (omitted.omitted_fC<=.001).all() and
            (omitted.omitted_fC<=1e-6*omitted.Q_avalanche_fC).all(),"omission budget")
    # Recompute non-main charge by adding actual non-main wires, not subtracting nearly
    # equal floating-point totals. Old moment files have no historical per-file hashes;
    # check census and birth against sealed ledger, seal inspected bytes now.
    mh={};corrected=[]
    for row in ledger.itertuples(index=False):
        qoff=0.
        if row.n_clouds:
            f=src/"moments"/(row.id+".csv");m=pd.read_csv(f,float_precision="round_trip")
            need(len(m)==row.n_clouds and np.isclose(m.N_fC.sum(),row.birth_fC,rtol=1e-12,atol=1e-8)
                 and (m.N_fC>0).all(),"moment census "+row.id)
            wq=m.groupby("wire").N_fC.sum().to_numpy()
            need(len(wq)==row.wire_count,"wire census "+row.id)
            if len(wq)>1:qoff=float(np.sort(wq)[:-1].sum())
            mh[str(f.relative_to(src))]=sha(f)
        corrected.append(qoff)
    ledger["off_main_corrected_fC"]=corrected
    need((ledger.off_main_corrected_fC>=0).all(),"negative corrected charge")
    st=pd.read_csv(src/"STANDARD/g4_steps.csv",float_precision="round_trip");st=st[st.edep_eV>0]
    ref=pd.read_csv(src/"reference.csv").set_index("node")
    out.mkdir();results=[];detail=[];sens=[];offs=[]
    for j in p["heed_jobs"]:
        node=j["node"];g=ledger[ledger.node==node];base=dict(node=node,E_eV=j["E_eV"],geometry=j["geometry"])
        el=pd.read_csv(src/j["id"]/"electrons.csv",float_precision="round_trip");el=el[el.retained==1]
        ht=pd.read_csv(src/j["id"]/"status.csv")
        need(ht.rep.tolist()==list(range(n)) and np.array_equal(el.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.kept_electrons),"Heed census")
        hr=el.rep.to_numpy(int);hz=el[["u_mm","v_mm","w_mm"]].to_numpy(float);hw=np.ones(len(hz))
        rr,zz,tt,w=placements(st[st.node==node],n,"MIDPOINT");good=keep(zz);rr,zz,tt,w=rr[good],zz[good],tt[good],w[good]
        hv=evaluate(lut,table,hr,hz,hw,n,False);gv=evaluate(lut,table,rr,zz,w,n,True)
        hc=reference(aggregates(lut,hr,hz,hw,n,arr));gc=candidate(aggregates(lut,rr,zz,w,n,arr),"BINOMIAL_F02")
        for arm,x,cond in ((ARMS[0],gv,gc),(ARMS[1],hv,hc)):
            a=g[g.arm==arm].sort_values("rep");need(a.rep.tolist()==list(range(n)),"event order")
            need(np.allclose(a.analytic_birth_fC,cond["birth_mean"],rtol=1e-12,atol=1e-8),"birth reconstruction")
            m=a.multiwire.to_numpy(float);prob=x[:,1];sd=np.sqrt(np.sum(prob*(1-prob)))
            nm,nv=mixed(cond,"N");bm,bv=mixed(cond,"birth")
            detail.append(dict(**base,arm=arm,expected_N=nm,N_var=nv,expected_birth=bm,birth_var=bv,
                expected_nearest_multiwire=float(x[:,4].mean()),expected_avalanche_multiwire=float(prob.mean()),
                sampled_multiwire=float(m.mean()),multiwire_mc_z=float((m-prob).sum()/sd) if sd>0 else None,
                expected_avalanche_wires=float(x[:,2].mean()),sampled_wires=float(a.wire_count.mean())))
        for metric,col in (("nearest_multiwire",4),("avalanche_multiwire",1),("avalanche_wires",2)):
            x,y=gv[:,col],hv[:,col]
            results.append(dict(**base,metric=metric,candidate_mean=float(x.mean()),heed_mean=float(y.mean()),
                difference=float(x.mean()-y.mean()),difference_ci95=diff_ci(x,y,PL.rng_for(SALT,node,metric))))
        # Corrected off-main charge: undefined ratio when Heed mean is zero, not epsilon ratios.
        x=g[g.arm==ARMS[0]].off_main_corrected_fC;y=g[g.arm==ARMS[1]].off_main_corrected_fC
        offs.append(dict(**base,**boot(x,y,PL.rng_for(SALT,"offmain",node))))
        if (j["E_eV"],j["geometry"]) in {(8000,"CENTER_OBLIQUE"),(8000,"MIDGAP_OBLIQUE_OUT"),(10000,"CENTER_PARALLEL")}:
            for sigma in (0.,.05,.10,.20):
                r,z,q,lost=(rr,zz,w,0.) if sigma==0 else broaden(rr,zz,w,n,sigma)
                x=evaluate(lut,table,r,z,q,n,True);c=candidate(aggregates(lut,r,z,q,n,arr),"BINOMIAL_F02")
                sens.append(dict(**base,sigma_u_mm=sigma,quadrature_mass_rejected=lost,
                    candidate_multiwire=float(x[:,1].mean()),heed_multiwire=float(hv[:,1].mean()),
                    candidate_wire_count=float(x[:,2].mean()),heed_wire_count=float(hv[:,2].mean()),
                    birth_ratio=float(c["birth_mean"].mean()/hc["birth_mean"].mean())))
    tables={"occupancy":pd.DataFrame(results),"conditional":pd.DataFrame(detail),"u_spread_sensitivity":pd.DataFrame(sens),
        "offmain_corrected":pd.DataFrame(offs),"omissions":omitted,
        "corrected_events":ledger[["id","node","rep","arm","off_main_wire_fC","off_main_corrected_fC"]]}
    for name,t in tables.items():t.to_csv(out/(name+".csv"),index=False)
    PL.jwrite(out/"inspected_moments_sha256.json",mh)
    PL.jwrite(out/"summary.json",dict(status="WIRE_DIAGNOSTIC_NOT_NEW_VALIDATION",input_sha256={str(f):sha(f) for f in (src/"summary.json",src/"plan.json",ld/"lut.npz",Path(__file__).resolve())},
        output_sha256={f.name:sha(f) for f in out.iterdir() if f.is_file()},seconds=time.perf_counter()-t0,
        scope="Exact finite-cell-pool wire-set occupancy conditional on archived source; independent mark draws, candidate binomial iid midpoint marks and Heed fixed starts. Nearest wire not actual collection. Independent injection bootstrap of conditional means; no pool uncertainty. u-only 3-point quadrature mass-preserving spread sensitivity on already inspected failing nodes, not a fitted or validated physical model. No new transport, avalanche draws or K2A. Corrected off-main from checked moment wire sums; moment hashes established now, not historical seals."))
    print("Exact conditional multiwire comparison; absolute probability differences")
    print(tables["occupancy"].query("metric != 'avalanche_wires'").to_string(index=False))
    print("\nConditional count and birth mixture variances, and sampled multiwire MC checks")
    print(tables["conditional"].to_string(index=False))
    print("\nDevelopment-only transverse spread sensitivity")
    print(tables["u_spread_sensitivity"].to_string(index=False))
    print("\nCorrected off-main charge")
    print(tables["offmain_corrected"][["E_eV","geometry","candidate_mean","heed_mean","ratio","ratio_ci95"]].to_string(index=False))
    print("\nOmissions")
    print(omitted[["id","k2a_status","Q_avalanche_fC","omitted_fC","omitted_clouds"]].to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()

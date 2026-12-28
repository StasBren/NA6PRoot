import subprocess,csv,glob,sys,os,numpy as np
sys.path.insert(0,'/home/claude/w/ok'); from analyse import gfit
ang=np.radians(np.arange(72)*5-177.5)
def sd(h): R=abs((np.exp(1j*ang)*h).sum())/h.sum(); return np.degrees(np.sqrt(-2*np.log(min(1,R)))) if h.sum() else np.nan
def table(p):
    R=list(csv.reader(open(p)))[1:]; return {int(r[6]):(float(r[7]),sd(np.array([float(x) for x in r[14:]])),np.array([float(x) for x in r[14:]]),float(r[9]),int(r[5])) for r in R if len(r)==86}
def dr(f,S,rend):
    o=subprocess.run(['./na60_drift','318.09',f,str(S),'40'],capture_output=True,text=True,env=dict(os.environ,REND=str(rend))).stdout.split('\n'); return {l.split()[0]:(float(l.split()[2]),np.array([float(x) for x in l.split()[3:]])) for l in o if l}
if __name__=='__main__':
    for m in 'DC':
        a,b=table(f'na60/{m}_sc1.csv'),table(f'na60/{m}_sc0.csv'); 
        for n,t in(('sc on',a),('sc off',b)):
            g=np.array([v[0] for v in t.values()]); s=np.array([v[1] for v in t.values()]); q=g>1000; T=sum(v[2] for v in t.values()); mx=np.array([v[3] for v in t.values()])
            print(m,n,'n',len(g),'gain %.0f+-%.0f'%(g.mean(),g.std()/len(g)**.5),'median own SD %.1f'%np.median(s[q]),'charge-weighted SD %.1f'%(np.sum(s[q]*g[q])/g[q].sum()),'>30: %d/%d'%((s[q]>30).sum(),q.sum()),'sum FWHM %.1f'%gfit(T),'field max median %.0f, 90%% %.0f kV/cm'%(np.median(mx),np.quantile(mx,.9)))
        out=[]
        for k,v in a.items():
            f=f'na60/{m}_sc1.csv.ions{v[4]}.f32'
            if v[0]>1000 and os.path.exists(f): x,y=dr(f,0,125),dr(f,1,125); out.append((v[0],sd(x['grid'][1]),sd(y['grid'][1]),x['grid'][0],y['grid'][0]))
        o=np.array(out); w=o[:,0]; print(m,'at r=125 um (200 ns): SD without/with ion repulsion: median %.1f / %.1f, charge-weighted %.1f / %.1f; z rms median %.1f / %.1f um'%(np.median(o[:,1]),np.median(o[:,2]),(o[:,1]*w).sum()/w.sum(),(o[:,2]*w).sum()/w.sum(),np.median(o[:,3]),np.median(o[:,4])))
        for lo,hi in((1e3,3e4),(3e4,1e5),(1e5,3e5),(3e5,1e8)):
            q=(w>=lo)&(w<hi); 
            if q.sum()>4: print('   ions %.0e-%.0e'%(lo,hi),q.sum(),'SD %.1f -> %.1f'%(np.median(o[q,1]),np.median(o[q,2])),'z %.1f -> %.1f'%(np.median(o[q,3]),np.median(o[q,4])))
        np.save(f'na60/{m}_drift.npy',o)

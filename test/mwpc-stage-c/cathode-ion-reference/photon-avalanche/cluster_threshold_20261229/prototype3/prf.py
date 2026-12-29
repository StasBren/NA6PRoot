import sys; from p3_compare import *; from run96_strips import load, solve
def rel_data():
    import os
    if os.path.exists('prf_data.npy'): return np.load('prf_data.npy')
    R=load(); o=[]
    for p in (0,1):
        dead=frozenset(CH[f'dead{p}'].tolist())
        for r in R:
            a=np.array(r[f'strips{p}'].split(),float)
            if len(a)<3: continue
            s,u=solve(float(r[f'pos{p}']),a,dead)
            if u!=1: continue
            k=a.argmax()
            if 0<k<len(a)-1 and s[k+1]-s[k-1]==2: o.append((p,a[k],a[k-1],a[k+1],len(a),s[k]))
    o=np.array(o); np.save('prf_data.npy',o); return o
def rel_mc(cl,w):
    f=cl['first']; o=[]; q,s=cl['q'],cl['s']
    for j in np.flatnonzero(cl['n']>=3):
        a=q[f[j]:f[j]+cl['n'][j]]; k=a.argmax()
        if 0<k<len(a)-1 and s[f[j]+k+1]-s[f[j]+k-1]==2: o.append((cl['pl'][j],a[k],a[k-1],a[k+1],len(a),s[f[j]+k],w[cl['ev'][j]]))
    return np.array(o)
def show(o,w=None,t=''):
    w=np.ones(len(o)) if w is None else w; m1=np.minimum(o[:,2],o[:,3]); m2=np.maximum(o[:,2],o[:,3]); r=[]
    for b in range(200,1000,100):
        m=(o[:,1]>=b)&(o[:,1]<b+100); r.append((np.average((m1+m2)[m]/2,weights=w[m]),np.average(m2[m],weights=w[m]),np.average(m1[m],weights=w[m])))
    r=np.array(r); print(t,'mean nb',r[:,0].round().astype(int),'larger',r[:,1].round().astype(int),'smaller',r[:,2].round().astype(int)); 
    m=(o[:,1]>400)&(o[:,1]<1000); p=np.polyfit(o[m,1],(m1+m2)[m]/2,1,w=np.sqrt(w[m])); print('     slope %.3f intercept %.1f pedestal %.1f'%(p[0],p[1],p[1]/(1-p[0])))
if __name__=='__main__':
    d=rel_data(); show(d[d[:,1]<1000],None,'DATA')
    for f in sys.argv[1:]:
        z=np.load(f)
        for g,p0 in ((3,50),(3,0),(3,70)):
            cl,Nt=simulate(f,g,p0,Q=z['Q'],Ntr=z['Ntr']); w,_,_=weights(cl,Nt); o=rel_mc(cl,w); o=o[o[:,1]<1000]; show(o,o[:,6],f'{f} g{g} p0 {p0}')

import csv,glob,sys,numpy as np
from scipy.optimize import curve_fit
ang=np.arange(72)*5-177.5
def wg(x,a,s,b=0): return a*sum(np.exp(-.5*((x+360*k)/s)**2) for k in(-1,0,1))+b
def half(h):                      # width at half maximum of the fold-symmetrised profile, linear interpolation
    p=(h+h[::-1])/2; q=p[36:]/p[35:37].max(); i=np.argmax(q<.5) 
    if not (q<.5).any(): return 360.
    return 2*(2.5+5*(i-1)+5*(q[i-1]-.5)/(q[i-1]-q[i])) if i else 5.
def gfit(h):
    try: p,_=curve_fit(wg,ang,h/h.max(),[1,40]); return 2.3548*abs(p[1])
    except Exception: return np.nan
def load(p):
    R=list(csv.reader(open(p)))[1:]; return np.array([[float(x) for x in r[1:]] for r in R])
def result(a,nb=200,ne=227):
    H=a[:,11:]; g=a[:,5]; rng=np.random.default_rng(1); T=H.sum(0); ev=np.array([[gfit(h),half(h)] for h in (H[rng.integers(0,len(H),ne)].sum(0) for _ in range(nb))])
    bs=[gfit(H[rng.integers(0,len(H),len(H))].sum(0)) for _ in range(100)]
    c=(np.exp(1j*np.radians(ang))*H).sum(1); ok=g>0; own=np.degrees(np.sqrt(-2*np.log(np.clip(abs(c[ok])/g[ok],1e-9,1)))); 
    return dict(n=len(a),gain=g.mean(),gerr=g.std()/len(g)**.5,fit=gfit(T),fiterr=np.std(bs),half=half(T),event=np.nanmean(ev[:,0]),eventsd=np.nanstd(ev[:,0]),own=np.median(own),opp=T[abs(ang)>90].sum()/T.sum(),z=2.3548*np.std(a[:,9]),photon=a[:,8].sum()/max(1,g.sum()))
if __name__=='__main__':
    print('sample n gain gauss-FWHM +- half-max  with20res  X-ray-event(sd) single-SD opposite-half zFWHM_um')
    for p in sorted(glob.glob('camp1/*.csv')):
        a=load(p); 
        if len(a)<20: continue
        r=result(a); print(p[6:-4].rsplit('_s',1)[0],r['n'],'%.0f+-%.0f'%(r['gain'],r['gerr']),'%.1f+-%.1f'%(r['fit'],r['fiterr']),'%.1f'%r['half'],'%.1f'%np.hypot(r['fit'],20),'%.1f(%.1f)'%(r['event'],r['eventsd']),'%.1f'%r['own'],'%.3f'%r['opp'],'%.0f'%r['z'])

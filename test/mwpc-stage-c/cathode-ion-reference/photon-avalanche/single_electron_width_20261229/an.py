import csv,glob,numpy as np
D=lambda R:np.degrees(np.sqrt(-2*np.log(np.clip(R,1e-12,1))))
def fold(x): return (x+180)%360-180
rng=np.random.default_rng(1)
for p in sorted(glob.glob('out/*_p*.csv')):
    R=[r for r in csv.DictReader(open(p))]; Q=np.array([float(r['ions']) for r in R]); K=[r for r in R if float(r['ions'])>=100]
    q=np.array([float(r['ions']) for r in K]); m=np.array([float(r['c1'])+1j*float(r['s1']) for r in K]); s=D(abs(m)); th=np.degrees(np.angle(m)); o=np.array([len(x) for x in [K]])
    f=np.array([float(r['first_deg']) for r in K]); mw=np.array([int(r['wires']) for r in K])
    b=np.argsort(q); h=len(b)//4
    print(p[4:-4],'E100',R[0]['E100'],'n',len(K),'gain %.0f+-%.0f'%(Q.mean(),Q.std()/len(Q)**.5),'own SD med %.1f (68%% %.1f-%.1f) max %.0f'%(np.median(s),*np.percentile(s,[16,84]),s.max()),'qw own %.1f'%D((q*abs(m)).sum()/q.sum()),'landing(centroid) %.1f'%D(abs(np.exp(1j*np.radians(th)).mean())),'combined %.1f'%D(abs((q*m).sum())/q.sum()),'rel. to first ionisation %.1f'%D(abs((q*m*np.exp(-1j*np.radians(f))).sum())/q.sum()),'low/high quartile own %.1f/%.1f'%(np.median(s[b[:h]]),np.median(s[b[-h:]])),'multiwire',(mw>1).sum())

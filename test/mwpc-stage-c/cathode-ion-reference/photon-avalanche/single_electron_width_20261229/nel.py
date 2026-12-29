import sys,glob,numpy as np; sys.path.insert(0,'/home/claude/w/ok'); from analyse import load,gfit,ang
D=lambda R:np.degrees(np.sqrt(-2*np.log(np.clip(R,1e-9,1)))); rng=np.random.default_rng(5); e=np.exp(1j*np.radians(ang))
for pat in('A_w25.4_v1300','A_w25.4_v1800','A_w25.4_v1900','A_w25.4_v2000','A_w25.4_v1900'):
    F=glob.glob(f'/home/claude/w/ok/camp1/{pat}_*csv')
    if not F: continue
    a=np.vstack([load(f) for f in F]); a=a[a[:,5]>=20]; H=a[:,11:]
    print(pat,'n avalanches',len(a),'mean ions %.0f'%a[:,5].mean())
    m=(H*e).sum(1)/H.sum(1); print('  own SD median %.1f  landing SD %.1f  common-frame SD %.1f, common FWHM %.1f'%(np.median(D(abs(m))),D(abs((m/abs(m)).mean())),D(abs((H*e).sum())/H.sum()),gfit(H.sum(0))))
    for N in(1,2,3,5,10,20,50,227,1000):
        s=[];c=[]
        for _ in range(400):
            h=H[rng.integers(0,len(H),N)].sum(0); z=(h*e).sum()/h.sum(); s.append(D(abs(z))); c.append(np.degrees(np.angle(z)))
        print('  N=%4d SD about own centre: median %.1f (68%% %.1f-%.1f)  centre jitter %.1f'%(N,np.median(s),*np.percentile(s,[16,84]),np.std(c)))

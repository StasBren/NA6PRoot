import csv,glob,os,sys,numpy as np; sys.path.insert(0,'/home/claude/w/ok'); from analyse import gfit
D=lambda R:np.degrees(np.sqrt(-2*np.log(np.clip(R,1e-9,1)))); rng=np.random.default_rng(3)
for n in('ref','iso','flat','green','pen0','pen80','v1800'):
    a=np.genfromtxt(n+'.csv',delimiter=',',skip_header=1); g=a[:,0]; b=a[g>=256]; s=D(np.hypot(b[:,1],b[:,2])); q=b[:,0]
    e=np.std([np.median(rng.choice(s,len(s))) for _ in range(500)]); print('%-6s gain %.0f n %d own SD median %.2f +- %.2f, 68%% %.1f-%.1f, max %.1f; along wire SD %.1f um; mean r %.1f um; charge-weighted %.1f'%(n,g.mean(),len(b),np.median(s),e,*np.percentile(s,[16,84]),s.max(),np.median(b[:,6]),np.median(b[:,5]),D((q*np.hypot(b[:,1],b[:,2])).sum()/q.sum())))
ang=np.arange(72)*5-177.5; E=np.exp(1j*np.radians(ang)); M={'ch4_12':77,'ch4_25':61,'ch4_127':33}
for n,m in M.items():
    if not os.path.exists(n+'.csv'): continue
    a=np.genfromtxt(n+'.csv',delimiter=',',skip_header=1,invalid_raise=False); a=a[a[:,0]>0]; H=a[:,1:]; T=H.sum(0); w=gfit(T); err=np.std([gfit(H[rng.integers(0,len(H),len(H))].sum(0)) for _ in range(100)]); big=a[a[:,0]>=20][:,1:]; print(n,'n',len(a),'mean ions %.0f'%a[:,0].mean(),'total FWHM fit %.1f +- %.1f, 2.355SD %.1f, own SD %.1f | measured raw %d, corrected %.1f, ratio %.2f'%(w,err,2.355*D(abs((T*E).sum())/T.sum()),np.median(D(abs((big*E).sum(1))/big.sum(1))) if len(big) else 0,m,(m*m-400)**.5,w/(m*m-400)**.5))

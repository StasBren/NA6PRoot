import sys,glob,numpy as np; sys.path.insert(0,'ok'); from analyse import load,ang
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=lambda R:np.degrees(np.sqrt(-2*np.log(np.clip(R,1e-9,1)))); rng=np.random.default_rng(12); e=np.exp(1j*np.radians(ang))
a=load(glob.glob('ok/camp1/A_w25.4_v1900_*csv')[0]); a=a[a[:,5]>=20]; H=a[:,11:]
plt.rcParams.update({'font.size':12}); fig,ax=plt.subplots(1,2,figsize=(13,5.2),constrained_layout=True)
I=rng.choice(np.where(a[:,5]>2000)[0],6,replace=False)
for k,i in enumerate(I): ax[0].step(ang,H[i]/H[i].sum()*100,where='mid',color='#7a9cc6',lw=1.3,label='six single-electron avalanches (SD about 17° each)' if k==0 else None)
T=H[rng.integers(0,len(H),227)].sum(0); ax[0].step(ang,T/T.sum()*100,where='mid',color='#c0392b',lw=2.8,label='227 electrons added (SD about 28°)')
ax[0].set(xlim=(-120,120),xlabel='angle around the wire (deg), 0 = side of the X-ray spot',ylabel='share of ions per 5° (%)',ylim=(0,None)); ax[0].legend(frameon=False,fontsize=10.5,loc='upper left'); ax[0].set_ylim(0,ax[0].get_ylim()[1]*1.25)
N=[1,2,3,5,10,20,50,100,227,1000]; M=[];L=[];U=[]
for n in N:
    s=[]
    for _ in range(500): h=H[rng.integers(0,len(H),n)].sum(0); s.append(D(abs((h*e).sum()/h.sum())))
    p=np.percentile(s,[16,50,84]); M.append(p[1]);L.append(p[0]);U.append(p[2])
ax[1].fill_between(N,L,U,color='#c0392b',alpha=.18,lw=0,label='68% of events'); ax[1].plot(N,M,'o-',color='#c0392b',label='median event'); ax[1].axvline(227,color='gray',ls=':'); ax[1].text(215,8,'55Fe X-ray',rotation=90,ha='right',va='bottom',color='gray')
ax[1].set(xscale='log',xlabel='number of starting electrons in the event',ylabel='SD of all ions about their common centre (deg)',ylim=(0,42)); ax[1].legend(frameon=False,loc='lower right')
fig.suptitle('Simulated Okuno counter: Ar/CH4 90:10, 25.4 µm wire, 1900 V, start 10 mm away, no ion repulsion (386 avalanches)',fontsize=12); fig.savefig('/home/claude/out/one_vs_227.png',dpi=140)
